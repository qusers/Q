"""Chemically explicit endpoint states of an alchemical site.

A :class:`ChemicalState` is one endpoint Hamiltonian of a residue-local site, written out
term by term: atoms with type and charge, the bond graph, the bonded terms that graph
implies (angles, proper torsions) plus explicit impropers, each with its resolved
parameters, and the exclusion / 1-4 relationships. It also carries stereo labels, which a
force field may or may not encode in any term (see :mod:`QligFEP.alchemy.diff`).

The site sits between *context* atoms (by default full Ala flanks, named ``-X`` and
``+X``) so that every term reaching across the peptide bonds is present. Only terms with
at least one site atom belong to the site Hamiltonian; context-only terms are omitted.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field

from .forcefield import QForceField

#: Kinds of bonded terms, in reporting order.
TERM_KINDS = ("bonds", "angles", "torsions", "impropers")


@dataclass(frozen=True)
class Atom:
    name: str
    type: str
    charge: float
    element: str
    site: bool  # False for context atoms of the neighbouring residues


def _orient(key: tuple[str, ...]) -> tuple[str, ...]:
    """Direction-independent key for a chain term (bond, angle, torsion, improper)."""
    return min(key, key[::-1])


@dataclass
class ChemicalState:
    """One endpoint of a residue-local alchemical site."""

    name: str
    atoms: dict[str, Atom]
    bonds: set[frozenset[str]]
    impropers: list[tuple[str, str, str, str]] = field(default_factory=list)
    stereo: dict[str, str] = field(default_factory=dict)  # atom -> label, e.g. CA -> "L"
    terms: dict[str, dict[tuple[str, ...], object]] = field(default_factory=dict)
    provenance: dict[str, str] = field(default_factory=dict)

    # -- graph helpers ----------------------------------------------------------

    @property
    def site_atoms(self) -> list[str]:
        return [n for n, a in self.atoms.items() if a.site]

    def neighbours(self, name: str) -> set[str]:
        return {other for bond in self.bonds if name in bond for other in bond if other != name}

    def _adjacency(self) -> dict[str, set[str]]:
        adj: dict[str, set[str]] = {n: set() for n in self.atoms}
        for a, b in (tuple(bond) for bond in self.bonds):
            adj[a].add(b)
            adj[b].add(a)
        return adj

    def angles(self) -> set[tuple[str, str, str]]:
        adj = self._adjacency()
        out = set()
        for j, nbrs in adj.items():
            for i in nbrs:
                for k in nbrs:
                    if i < k:
                        out.add(_orient((i, j, k)))
        return {t for t in out if any(self.atoms[n].site for n in t)}

    def torsions(self) -> set[tuple[str, str, str, str]]:
        adj = self._adjacency()
        out = set()
        for bond in self.bonds:
            j, k = tuple(bond)
            for i in adj[j] - {k}:
                for l in adj[k] - {j}:
                    if i != l:
                        out.add(_orient((i, j, k, l)))
        return {t for t in out if any(self.atoms[n].site for n in t)}

    def pair_relations(self, max_separation: int = 3) -> dict[frozenset[str], int]:
        """Shortest bond separation (1, 2 or 3) of every pair involving a site atom.

        Separations 1-2 are excluded from nonbonded interactions in Q, 3 is the 1-4
        (scaled) relation; anything further apart interacts normally and is omitted.
        """
        adj = self._adjacency()
        out: dict[frozenset[str], int] = {}
        for start in self.atoms:
            if not self.atoms[start].site:
                continue
            seen = {start: 0}
            queue = deque([start])
            while queue:
                node = queue.popleft()
                if seen[node] == max_separation:
                    continue
                for nxt in adj[node]:
                    if nxt not in seen:
                        seen[nxt] = seen[node] + 1
                        queue.append(nxt)
            for other, sep in seen.items():
                if sep:
                    key = frozenset((start, other))
                    out[key] = min(sep, out.get(key, sep))
        return out

    # -- parameters ---------------------------------------------------------------

    def parameterize(self, ff: QForceField) -> "ChemicalState":
        """Resolve the parameters of every site term against a Q force field.

        Unresolved terms keep their type tuple (prefixed ``UNRESOLVED``), so two
        endpoints are still compared by chemistry when the parameter file lacks a term.
        """
        def types(key):
            return tuple(self.atoms[n].type for n in key)

        def resolve(lookup, key):
            t = types(key)
            value = lookup(t)
            return value if value is not None else ("UNRESOLVED", t)

        self.terms = {
            "bonds": {tuple(sorted(b)): resolve(ff.bond, tuple(sorted(b)))
                      for b in self.bonds if any(self.atoms[n].site for n in b)},
            "angles": {t: resolve(ff.angle, t) for t in self.angles()},
            "torsions": {t: resolve(ff.torsion, t) for t in self.torsions()},
            "impropers": {_orient(t): resolve(ff.improper, t) for t in self.impropers},
        }
        self.provenance.setdefault("force_field", " + ".join(ff.source))
        return self

    # -- construction from a Q library --------------------------------------------

    @classmethod
    def from_q_residue(
        cls,
        ff: QForceField,
        residue: str,
        *,
        previous: str = "ALA",
        following: str = "ALA",
        chirality: str = "L",
    ) -> "ChemicalState":
        """Build the endpoint state of ``residue`` embedded as ``previous-residue-following``.

        ``chirality`` labels the alpha carbon (``L`` or ``D``); glycine gets none. The
        label is metadata: a force field such as OPLS-AA/M has no D residues and no
        term that distinguishes the two, which is exactly what the diff must surface.
        """
        prefixes = {-1: "-", 0: "", 1: "+"}
        entries = {-1: ff.residues[previous], 0: ff.residues[residue], 1: ff.residues[following]}

        def state_name(offset: int, name: str) -> str | None:
            if name.startswith("-"):
                offset, name = offset - 1, name[1:]
            elif name.startswith("+"):
                offset, name = offset + 1, name[1:]
            return None if abs(offset) > 1 else prefixes[offset] + name

        atoms: dict[str, Atom] = {}
        bonds: set[frozenset[str]] = set()
        impropers: list[tuple[str, str, str, str]] = []
        for offset, entry in entries.items():
            for name, atom_type, charge in entry.atoms:
                key = state_name(offset, name)
                atoms[key] = Atom(key, atom_type, charge, ff.element(atom_type), offset == 0)
            for a, b in entry.bonds:
                bonds.add(frozenset((state_name(offset, a), state_name(offset, b))))
        for offset, entry in entries.items():
            for imp in entry.impropers:
                names = tuple(state_name(offset, n) for n in imp)
                if all(n in atoms for n in names) and any(atoms[n].site for n in names):
                    impropers.append(names)
        # peptide bonds to the flanks
        bonds.add(frozenset((state_name(-1, entries[-1].tail), entries[0].head)))
        bonds.add(frozenset((entries[0].tail, state_name(1, entries[1].head))))

        stereo = {} if residue == "GLY" else {"CA": chirality}
        state = cls(
            name=f"{'D-' if chirality == 'D' and residue != 'GLY' else ''}{residue}",
            atoms=atoms,
            bonds=bonds,
            impropers=impropers,
            stereo=stereo,
            provenance={"builder": "ChemicalState.from_q_residue", "residue": residue, "context": f"{previous}-X-{following}"},
        )
        return state.parameterize(ff)
