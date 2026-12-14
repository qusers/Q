"""Hybrid (single-residue) topologies for relative ligand FEP in Q.

The classic QligFEP setup is a *dual topology*: ligand A (residue ``LIG``) and ligand B
(residue ``LID``) are both present in full, every atom of A is turned into a dummy in
state 2, every atom of B is a dummy in state 1, and distance restraints keep the two
copies on top of each other.

This module builds a *hybrid topology* instead. The atom mapping between A and B defines
a **core**: each mapped pair becomes a single atom in the hybrid that changes its atom
type and charge from A to B (``C  C`` in the FEP file instead of ``C  DUM``). Atoms that
are not mapped (``unique A`` / ``unique B``) are kept as dummies in the state where they
do not exist, exactly as in the dual topology. The resulting ``.fep`` file has fewer
perturbed atoms, no inter-ligand distance restraints, and a single ``LIG`` residue.

Dummy atoms
-----------
The unique atoms of each ligand are partitioned into **dummy groups**. A dummy group is a
set of unique atoms of one ligand that hangs from a single core atom j, its bond anchor.
In the state where the group is a dummy, only these bonded terms are kept (at the
parameters of the ligand the group belongs to):

* bonds, angles and impropers whose atoms all lie in the group or are j;
* the angles i-j-k between a group atom i and one core neighbour k of j, the angle anchor.

Every proper torsion with a dummy atom is switched off, and so is any other term between
the group and the core or another group. A group that is bonded to two core atoms (part of
a ring that is only partly in the core) therefore keeps one of its two attachments. The
group then moves freely about its anchor, and its contribution to the free energy is the
same in both legs of the thermodynamic cycle.

The core comes from a geometry-based Kartograf mapping (see :mod:`QligFEP.hybrid_mapping`).
Core atoms take the heavier of their two end-state masses. Terms that would couple a
unique-A atom with a unique-B atom are always switched off (qprep generates them from the
merged bond graph, but neither physical end state has them).

Scope: only the **end states** are defined here (which atoms are core, which bonded terms
exist in each state). Q mixes the two end-state energies linearly in lambda
(``E = l1*E1 + l2*E2``) and its own softcore handles the appearing and disappearing atoms.

Acknowledgement
---------------
The dummy-group scheme above is the one used by the single topology of timemachine
(https://github.com/proteneer/timemachine, Relay Therapeutics), which we gratefully
acknowledge. This module is an independent implementation for Q and its file formats and
shares no code with timemachine. It also differs in method: the core is a Kartograf
mapping with one distance cutoff, not timemachine's maximum common substructure search;
one dummy-group assignment is chosen, not enumerated; there are no chiral-volume
restraints; and the intermediate-lambda path is Q's. Q is not affiliated with or endorsed
by timemachine or Relay Therapeutics.

How Q applies the bonded changes
--------------------------------
* qprep builds every bond/angle/torsion of the merged bond graph and the explicit
  impropers we list in the hybrid ``.lib``. Topology parameters come from a
  per-hybrid-atom set of atom types written to the merged ``.prm``.
* Terms whose parameters differ between the two states (or exist in only one) are listed
  in the ``[change_bonds]``/``[change_angles]``/``[change_torsions]`` sections of the FEP
  file. Q then removes the topology copy and evaluates the per-state version.
* Q evaluates FEP-file impropers with a *harmonic* potential only, while the AMBER/OPLS
  ligand parameters use the periodic form ``k(1 + cos(2*phi - phi0))``. For periodic
  improper force fields a changing improper is therefore removed from the topology through
  ``[change_impropers]`` (code ``0 0``) and re-added as a multiplicity-2 Q-torsion.
* Q does not SHAKE redefined bonds. Redefined X-H bonds are therefore also written to
  ``[shake_constraints]``. The mapping step unmaps hydrogens whose X-H length changes
  (see :mod:`QligFEP.hybrid_mapping`), so these constraints have the same length in both
  states and stay valid when lambda changes during a run (NEQ switching).
* Unique-A x unique-B pairs are listed in ``[excluded_pairs]`` for both states.
"""

from __future__ import annotations

import itertools
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import numpy as np

from .logger import logger

# Parameters are compared after rounding so that tiny formatting differences between the
# two ligand .prm files (e.g. 1.4008 vs 1.40080) do not create spurious FEP entries.
_PRM_DECIMALS = 4

# Atom type names written for the hybrid. They only live in the merged .prm and FEP file,
# so they just need to not clash with the protein force field types (checked at runtime).
HYBRID_TYPE_PREFIX_A = "hya"
HYBRID_TYPE_PREFIX_B = "hyb"
DUMMY_TYPE = "DUM"


# --------------------------------------------------------------------------------------
# Ligand file parsing
# --------------------------------------------------------------------------------------


@dataclass
class LibAtom:
    name: str
    atom_type: str
    charge: float

    @property
    def element(self) -> str:
        return element_from_name(self.name)


@dataclass
class LigandParameters:
    """Everything needed from one ligand's ``.lib``, ``.prm`` and ``.pdb`` files.

    Atom indices are 0-based and follow the ``.lib`` order (which QligFEP requires to
    match the ``.pdb`` and ``.sdf`` order).
    """

    name: str
    atoms: list[LibAtom]
    bonds: list[tuple[int, int]]
    impropers: list[tuple[int, int, int, int]]
    vdw: dict[str, list[str]]
    bond_prm: dict[tuple[str, ...], tuple[float, ...]]
    angle_prm: dict[tuple[str, ...], tuple[float, ...]]
    torsion_prm: dict[tuple[str, ...], list[tuple[float, ...]]]
    improper_prm: dict[tuple[str, ...], tuple[float, ...]]
    coords: np.ndarray | None = None

    @property
    def n_atoms(self) -> int:
        return len(self.atoms)

    @property
    def charge(self) -> float:
        return sum(a.charge for a in self.atoms)

    # -- bonded parameter lookup by atom index -------------------------------------
    def _types(self, idxs) -> tuple[str, ...]:
        return tuple(self.atoms[i].atom_type for i in idxs)

    def bond_param(self, i: int, j: int) -> tuple[float, ...]:
        return _lookup_symmetric(self.bond_prm, self._types((i, j)), "bond", self.name)

    def angle_param(self, i: int, j: int, k: int) -> tuple[float, ...]:
        return _lookup_symmetric(self.angle_prm, self._types((i, j, k)), "angle", self.name)

    def torsion_param(self, i: int, j: int, k: int, m: int) -> list[tuple[float, ...]]:
        return _lookup_symmetric(self.torsion_prm, self._types((i, j, k, m)), "torsion", self.name)

    def improper_param(self, i: int, j: int, k: int, m: int) -> tuple[float, ...]:
        types = self._types((i, j, k, m))
        if types in self.improper_prm:
            return self.improper_prm[types]
        # Q looks impropers up with the outer atoms in any order around the central pair
        for perm in itertools.permutations((types[0], types[2], types[3])):
            cand = (perm[0], types[1], perm[1], perm[2])
            if cand in self.improper_prm:
                return self.improper_prm[cand]
        # qprep's first pass matches the four types in any order. Libraries converted from
        # SMIRNOFF list each improper centre as three quadruplets with the central atom first
        # and give one parameter line for the three.
        wanted = sorted(types)
        for key, value in self.improper_prm.items():
            if sorted(key) == wanted:
                return value
        raise KeyError(f"Missing improper parameters for types {types} in {self.name}.prm")


def element_from_name(name: str) -> str:
    """Element symbol from a ligand atom name such as ``Cl11`` or ``H22``."""
    match = re.match(r"([A-Za-z]+)", name)
    if not match:
        raise ValueError(f"Cannot infer element from atom name {name!r}")
    letters = match.group(1)
    if len(letters) >= 2 and letters[:2].capitalize() in {"Cl", "Br", "Na", "Mg", "Zn", "Fe", "Ca", "Li"}:
        return letters[:2].capitalize()
    return letters[0].upper()


def _lookup_symmetric(table: dict, types: tuple[str, ...], kind: str, ligname: str):
    if types in table:
        return table[types]
    rev = tuple(reversed(types))
    if rev in table:
        return table[rev]
    raise KeyError(f"Missing {kind} parameters for types {types} in {ligname}.prm")


def _sections(path: Path) -> dict[str, list[str]]:
    sections: dict[str, list[str]] = {}
    current = None
    for raw in Path(path).read_text().splitlines():
        line = raw.split("!")[0].strip()
        if not line or line.startswith(("*", "#")):  # blank, or a comment such as the provenance header
            continue
        if line.startswith("[") and "]" in line:
            current = line[1 : line.index("]")].strip().lower()
            sections.setdefault(current, [])
            continue
        if line.startswith("{"):
            current = None
            continue
        if current is not None:
            sections[current].append(line)
    return sections


def read_ligand_parameters(lig: str | Path, directory: str | Path = ".") -> LigandParameters:
    """Read ``{lig}.lib``, ``{lig}.prm`` and (if present) ``{lig}.pdb``."""
    directory = Path(directory)
    lig = str(lig)
    lib = _sections(directory / f"{lig}.lib")
    atoms = []
    for line in lib.get("atoms", []):
        parts = line.split()
        atoms.append(LibAtom(name=parts[1], atom_type=parts[2], charge=float(parts[3])))
    name_to_idx = {a.name: i for i, a in enumerate(atoms)}
    bonds = []
    for line in lib.get("bonds", []):
        a, b = line.split()[:2]
        bonds.append((name_to_idx[a], name_to_idx[b]))
    impropers = []
    for line in lib.get("impropers", []):
        impropers.append(tuple(name_to_idx[n] for n in line.split()[:4]))

    prm = _sections(directory / f"{lig}.prm")
    vdw = {}
    for line in prm.get("atom_types", []):
        parts = line.split()
        vdw[parts[0]] = parts[1:]
    bond_prm = {tuple(p[:2]): tuple(map(float, p[2:4])) for p in (ln.split() for ln in prm.get("bonds", []))}
    angle_prm = {tuple(p[:3]): tuple(map(float, p[3:])) for p in (ln.split() for ln in prm.get("angles", []))}
    torsion_prm: dict[tuple[str, ...], list[tuple[float, ...]]] = {}
    for p in (ln.split() for ln in prm.get("torsions", [])):
        fk, mult, phase = float(p[4]), float(p[5]), float(p[6])
        paths = float(p[7]) if len(p) > 7 else 1.0
        torsion_prm.setdefault(tuple(p[:4]), []).append((fk, mult, phase, paths))
    improper_prm = {
        tuple(p[:4]): tuple(map(float, p[4:6])) for p in (ln.split() for ln in prm.get("impropers", []))
    }

    coords = None
    pdb_path = directory / f"{lig}.pdb"
    if pdb_path.exists():
        xyz = []
        for line in pdb_path.read_text().splitlines():
            if line.startswith(("ATOM", "HETATM")):
                xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        coords = np.array(xyz)
        if len(coords) != len(atoms):
            raise ValueError(f"{pdb_path} has {len(coords)} atoms but {lig}.lib has {len(atoms)}")

    return LigandParameters(
        lig, atoms, bonds, impropers, vdw, bond_prm, angle_prm, torsion_prm, improper_prm, coords
    )


# --------------------------------------------------------------------------------------
# Graph helpers
# --------------------------------------------------------------------------------------


def adjacency(n_atoms: int, bonds) -> list[set[int]]:
    adj = [set() for _ in range(n_atoms)]
    for i, j in bonds:
        adj[i].add(j)
        adj[j].add(i)
    return adj


def enumerate_angles(adj: list[set[int]]) -> list[tuple[int, int, int]]:
    """All i-j-k angles (canonical: i < k), as qprep generates them from the bond list."""
    angles = []
    for j, nbrs in enumerate(adj):
        for i, k in itertools.combinations(sorted(nbrs), 2):
            angles.append((i, j, k))
    return angles


def enumerate_torsions(adj: list[set[int]]) -> list[tuple[int, int, int, int]]:
    """All i-j-k-l proper torsions with i != l (canonical: j < k)."""
    torsions = []
    for j, nbrs_j in enumerate(adj):
        for k in nbrs_j:
            if k <= j:
                continue
            for i in adj[j]:
                if i == k:
                    continue
                for m in adj[k]:
                    if m in (i, j):
                        continue
                    torsions.append((i, j, k, m))
    return torsions


def canonical(term):
    """Direction-independent key for bonds, angles and torsions (a tuple of atom indices)."""
    return min(term, term[::-1])


def improper_key(term: tuple[int, int, int, int]) -> tuple[int, frozenset]:
    """Impropers are identified by their central (2nd) atom and the set of outer atoms."""
    return (term[1], frozenset((term[0], term[2], term[3])))


def _round(values) -> tuple:
    return tuple(round(float(v), _PRM_DECIMALS) for v in values)


def _norm_torsion(components) -> tuple | None:
    """Torsion parameters as a sorted tuple of (fk/paths, |mult|, phase) components.

    Zero-force-constant components are dropped; an all-zero torsion becomes ``None``.
    """
    if components is None:
        return None
    norm = []
    for fk, mult, phase, paths in components:
        fk_eff = fk / paths if paths else fk
        if abs(fk_eff) < 10 ** (-_PRM_DECIMALS):
            continue
        norm.append(_round((fk_eff, abs(mult), phase)))
    return tuple(sorted(norm)) if norm else None


# --------------------------------------------------------------------------------------
# Hybrid topology
# --------------------------------------------------------------------------------------

Origin = Literal["core", "A", "B"]


@dataclass
class HybridAtom:
    """One atom of the hybrid residue."""

    index: int  # 0-based hybrid index (== Q-atom index - 1)
    name: str
    origin: Origin
    a_idx: int | None
    b_idx: int | None
    coord: np.ndarray | None = None


@dataclass
class TermState:
    """A bonded term as seen by both end states.

    ``atoms_s1``/``atoms_s2`` are the atom orders (hybrid indices) used by each state, which
    only matters for impropers. ``p1``/``p2`` are the parameters in each state, ``None``
    when the term is switched off in that state.
    """

    kind: str
    atoms_s1: tuple[int, ...]
    atoms_s2: tuple[int, ...]
    p1: object
    p2: object

    @property
    def topology_atoms(self) -> tuple[int, ...]:
        return self.atoms_s1 if self.p1 is not None else self.atoms_s2

    @property
    def changes(self) -> bool:
        return self.p1 != self.p2


@dataclass
class HybridTopology:
    """Hybrid single-residue topology of ligands A and B for a given core mapping.

    Args:
        lig_a: parameters of ligand A (state 1).
        lig_b: parameters of ligand B (state 2).
        mapping: core mapping, ``{index_in_A: index_in_B}`` (0-based, lib order).
        periodic_impropers: whether the force field uses periodic impropers (AMBER/OPLS);
            if False, changing impropers are written as harmonic Q-impropers.
    """

    lig_a: LigandParameters
    lig_b: LigandParameters
    mapping: dict[int, int]
    periodic_impropers: bool = True
    allow_core_bond_changes: bool = False
    atoms: list[HybridAtom] = field(default_factory=list)
    a2h: dict[int, int] = field(default_factory=dict)
    b2h: dict[int, int] = field(default_factory=dict)
    terms: dict[str, list[TermState]] = field(default_factory=dict)
    dummy_groups: list[DummyGroup] = field(default_factory=list)
    shortcut_pairs: dict = field(default_factory=dict)

    def __post_init__(self):
        validate_mapping(self.lig_a, self.lig_b, self.mapping, self.allow_core_bond_changes)
        self._build_atoms()
        self._build_terms()
        self._check_state_connectivity()

    # ---------------------------------------------------------------- atoms & graph
    def _build_atoms(self):
        a, b = self.lig_a, self.lig_b
        mapped_b = set(self.mapping.values())
        for i, atom in enumerate(a.atoms):
            origin = "core" if i in self.mapping else "A"
            self.atoms.append(HybridAtom(i, atom.name, origin, i, self.mapping.get(i)))
            self.a2h[i] = i
            if i in self.mapping:
                self.b2h[self.mapping[i]] = i
        used_names = {at.name for at in a.atoms}
        for j, atom in enumerate(b.atoms):
            if j in mapped_b:
                continue
            h = len(self.atoms)
            name = _unique_atom_name(atom.element, h + 1, used_names)
            used_names.add(name)
            self.atoms.append(HybridAtom(h, name, "B", None, j))
            self.b2h[j] = h
        self._set_coordinates()

    @property
    def n_atoms(self) -> int:
        return len(self.atoms)

    @property
    def bonds(self) -> list[tuple[int, int]]:
        bonds = {canonical(tuple(self.a2h[x] for x in bond)) for bond in self.lig_a.bonds}
        bonds |= {canonical(tuple(self.b2h[x] for x in bond)) for bond in self.lig_b.bonds}
        return sorted(bonds)

    def origin(self, h: int) -> Origin:
        return self.atoms[h].origin

    def _set_coordinates(self):
        """Core and unique-A atoms take A's coordinates; unique-B atoms take B's coordinates
        after superimposing B's core onto A's core (Kabsch), so that they sit on the
        hybrid's core geometry even if the input poses differ slightly. Each unique-B
        dummy group is then translated so that it keeps B's geometry relative to its bond
        anchor: the anchor takes A's position, which can sit away from B's aligned
        position (e.g. an element change that lengthens the anchor's bonds), and keeping
        B's absolute positions would distort the bonds between the anchor and the group
        (down to X-H distances that break SHAKE at the start of a run)."""
        a, b = self.lig_a, self.lig_b
        if a.coords is None or b.coords is None:
            return
        core_a = np.array([a.coords[i] for i in self.mapping])
        core_b = np.array([b.coords[j] for j in self.mapping.values()])
        rot, trans = kabsch(core_b, core_a)
        b_aligned = b.coords @ rot.T + trans
        for atom in self.atoms:
            atom.coord = (
                a.coords[atom.a_idx].copy() if atom.a_idx is not None else b_aligned[atom.b_idx].copy()
            )
        for group in find_dummy_groups(self):
            if group.side != "B":
                continue
            anchor = self.atoms[group.bond_anchor]
            shift = anchor.coord - b_aligned[anchor.b_idx]
            if not np.any(shift):
                continue
            logger.debug(
                f"Shifting unique-B group {sorted(group.atoms)} by {np.linalg.norm(shift):.3f} A "
                f"to follow its anchor {anchor.name}"
            )
            for h in group.atoms:
                self.atoms[h].coord = self.atoms[h].coord + shift
        # Q cannot handle two atoms on the exact same position
        for i, j in itertools.combinations(range(self.n_atoms), 2):
            if np.linalg.norm(self.atoms[i].coord - self.atoms[j].coord) < 0.05:
                self.atoms[j].coord = self.atoms[j].coord + 0.05
                logger.warning(
                    f"Hybrid atoms {self.atoms[i].name} and {self.atoms[j].name} overlap; "
                    "shifting the latter by 0.05 A"
                )

    # ---------------------------------------------------------------- bonded terms
    def _state_terms(self, lig: LigandParameters, to_h: dict[int, int]) -> dict[str, dict]:
        """Bonded terms of one ligand keyed by their hybrid key, with parameters."""
        adj = adjacency(lig.n_atoms, lig.bonds)
        out: dict[str, dict] = {"bond": {}, "angle": {}, "torsion": {}, "improper": {}}
        for i, j in lig.bonds:
            h = (to_h[i], to_h[j])
            out["bond"][canonical(h)] = (h, _round(lig.bond_param(i, j)))
        for i, j, k in enumerate_angles(adj):
            h = (to_h[i], to_h[j], to_h[k])
            out["angle"][canonical(h)] = (h, _round(lig.angle_param(i, j, k)))
        for t in enumerate_torsions(adj):
            h = tuple(to_h[x] for x in t)
            out["torsion"][canonical(h)] = (h, _norm_torsion(lig.torsion_param(*t)))
        # A centre listed once is identified by its four atoms: the two ligands may list them
        # in a different order and still share the term. A centre listed several times (the
        # three torsions of a SMIRNOFF improper) is identified by the atom order too: Q
        # evaluates each entry as the dihedral of its atoms in that order, so entries of the
        # two ligands are the same term only if their order is the same. Otherwise each stays
        # with its own state.
        by_centre: dict[frozenset, list] = {}
        for imp in lig.impropers:
            h = tuple(to_h[x] for x in imp)
            by_centre.setdefault(frozenset(h), []).append((h, _round(lig.improper_param(*imp))))
        for atom_set, entries in by_centre.items():
            for entry in entries:
                key = atom_set if len(entries) == 1 else (atom_set, entry[0])
                out["improper"][key] = entry
        return out

    def _build_terms(self):
        terms_a = self._state_terms(self.lig_a, self.a2h)
        terms_b = self._state_terms(self.lig_b, self.b2h)
        self.dummy_groups = find_dummy_groups(self)
        hadj = adjacency(self.n_atoms, self.bonds)
        generated = {
            "bond": {canonical(b): b for b in self.bonds},
            "angle": {canonical(t): t for t in enumerate_angles(hadj)},
            "torsion": {canonical(t): t for t in enumerate_torsions(hadj)},
            "improper": {},
        }
        for kind in ("bond", "angle", "torsion", "improper"):
            keys = list(generated[kind])
            keys += [k for k in terms_a[kind] if k not in generated[kind]]
            keys += [k for k in terms_b[kind] if k not in generated[kind] and k not in terms_a[kind]]
            states = []
            for key in keys:
                ta = terms_a[kind].get(key)
                tb = terms_b[kind].get(key)
                default_atoms = generated[kind].get(key) or (ta or tb)[0]
                atoms_s1 = ta[0] if ta else (tb[0] if tb else default_atoms)
                atoms_s2 = tb[0] if tb else (ta[0] if ta else default_atoms)
                p1, p2 = self._assign_states(kind, atoms_s1, ta, tb)
                states.append(TermState(kind, atoms_s1, atoms_s2, p1, p2))
            self.terms[kind] = states

    def _assign_states(self, kind, atoms, ta, tb):
        origins = {self.origin(h) for h in atoms}
        has_a, has_b = "A" in origins, "B" in origins
        if has_a and has_b:
            # Exists in neither physical end state: unique-A and unique-B never interact.
            return None, None
        pa = ta[1] if ta else None
        pb = tb[1] if tb else None
        if has_a:
            return pa, (pa if keep_dummy_term(self, kind, atoms) else None)
        if has_b:
            return (pb if keep_dummy_term(self, kind, atoms) else None), pb
        return pa, pb

    # ---------------------------------------------------------------- connectivity
    def changed_core_bonds(self) -> list[TermState]:
        """Core-core bonds that exist in only one end state."""
        return [
            t
            for t in self.terms["bond"]
            if (t.p1 is None) != (t.p2 is None) and all(self.origin(x) == "core" for x in t.atoms_s1)
        ]

    def _graph_distances(self, bonds, atoms, max_depth: int = 3) -> dict[frozenset, int]:
        """Bond-count distances (<= max_depth) between ``atoms`` using ``bonds``."""
        adj = adjacency(self.n_atoms, bonds)
        dist: dict[frozenset, int] = {}
        for start in atoms:
            frontier, seen = {start}, {start}
            for depth in range(1, max_depth + 1):
                frontier = {n for x in frontier for n in adj[x] if n not in seen}
                seen |= frontier
                for n in frontier:
                    if n in atoms and n != start:
                        dist.setdefault(frozenset((start, n)), depth)
        return dist

    def state_distances(self) -> tuple[dict, dict, dict, dict]:
        """Bond distances per state: physical (each ligand's own graph) and as Q sees them
        (every bond that is active in that state, including dummy bonds)."""
        real_a = {a.index for a in self.atoms if a.origin != "B"}
        real_b = {a.index for a in self.atoms if a.origin != "A"}
        phys_a = self._graph_distances([tuple(self.a2h[x] for x in b) for b in self.lig_a.bonds], real_a)
        phys_b = self._graph_distances([tuple(self.b2h[x] for x in b) for b in self.lig_b.bonds], real_b)
        q_a = self._graph_distances([t.atoms_s1 for t in self.terms["bond"] if t.p1 is not None], real_a)
        q_b = self._graph_distances([t.atoms_s1 for t in self.terms["bond"] if t.p2 is not None], real_b)
        return phys_a, phys_b, q_a, q_b

    def bond_change_exclusions(self) -> list[tuple[int, int]]:
        """Pairs that are 1-2/1-3 in one end state but would interact in the other.

        With a changed core bond, two atoms can be bonded in A and non-bonded in B, so in
        state B they would sit at a bond length from each other with full (or 1-4) Lennard-
        Jones/Coulomb interactions. These pairs are excluded in both states, which removes
        those (short-range, intramolecular) interactions from the physical end state where
        they exist; the error is intramolecular and largely cancels between the two legs.
        """
        if not self.changed_core_bonds():
            return []
        phys_a, phys_b, _, _ = self.state_distances()
        core = {a.index for a in self.atoms if a.origin == "core"}
        pairs = []
        for i, j in itertools.combinations(sorted(core), 2):
            key = frozenset((i, j))
            da, db = phys_a.get(key, 99), phys_b.get(key, 99)
            if min(da, db) <= 2 and max(da, db) >= 3:
                pairs.append((i, j))
        return pairs

    def _check_state_connectivity(self) -> None:
        """Warn when Q will exclude/scale a pair that is not excluded in the physical ligand.

        Q derives each state's exclusions from the bonds active in that state, so a dummy
        group bonded to two core atoms (a partly mapped ring) creates a shortcut through the
        dummy atoms. ``[excluded_pairs]`` can only add exclusions, so this cannot be fixed in
        the FEP file; it is reported instead. It should not occur, because a dummy group
        keeps only one of its attachments to the core in the dummy state.
        """
        phys_a, phys_b, q_a, q_b = self.state_distances()
        self.shortcut_pairs = {}
        for label, phys, q in (("A", phys_a, q_a), ("B", phys_b, q_b)):
            bad = [k for k, d in q.items() if d < phys.get(k, 99) and phys.get(k, 99) >= 3 and d <= 3]
            if bad:
                self.shortcut_pairs[label] = bad
                names = [tuple(self.atoms[x].name for x in sorted(k)) for k in bad[:6]]
                logger.warning(
                    f"{len(bad)} pair(s) of real atoms in state {label} are closer through dummy atoms than in "
                    f"the physical ligand (e.g. {names}); Q will exclude or 1-4 scale them in that state"
                )

    # ---------------------------------------------------------------- summaries
    def core_hybrid_indices(self) -> list[int]:
        return [a.index for a in self.atoms if a.origin == "core"]

    def summary(self) -> str:
        n_core = sum(a.origin == "core" for a in self.atoms)
        n_a = sum(a.origin == "A" for a in self.atoms)
        n_b = sum(a.origin == "B" for a in self.atoms)
        changed = {k: sum(t.changes for t in v) for k, v in self.terms.items()}
        return (
            f"Hybrid topology: {self.n_atoms} atoms = {n_core} core + {n_a} unique "
            f"{self.lig_a.name} + {n_b} unique {self.lig_b.name}; state-dependent terms: {changed}"
        )


def _unique_atom_name(element: str, number: int, used: set[str]) -> str:
    name = f"{element}{number}"
    while name in used:
        number += 1
        name = f"{element}{number}"
    if len(name) > 4:
        logger.warning(f"Hybrid atom name {name} is longer than 4 characters (PDB limit)")
    return name


def kabsch(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rotation ``R`` and translation ``t`` minimising ``|mobile @ R.T + t - target|``."""
    mc, tc = mobile.mean(axis=0), target.mean(axis=0)
    if len(mobile) < 3:
        return np.eye(3), tc - mc
    h = (mobile - mc).T @ (target - tc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return rot, tc - mc @ rot.T


def validate_mapping(
    lig_a: LigandParameters,
    lig_b: LigandParameters,
    mapping: dict[int, int],
    allow_core_bond_changes: bool = False,
) -> None:
    """Check the invariants the hybrid construction relies on.

    * the mapping is injective and within range;
    * hydrogens are only mapped onto hydrogens (Q keeps one mass per atom and SHAKEs X-H);
    * two core atoms are bonded in A iff they are bonded in B, so the core keeps the same
      bond graph (no ring breaking/forming inside the core). With
      ``allow_core_bond_changes`` heavy-atom core bonds may differ (each one is then on only
      in its own state); bonds to hydrogens must still be the same.
    """
    if len(set(mapping.values())) != len(mapping):
        raise ValueError("Atom mapping is not one-to-one")
    for i, j in mapping.items():
        if not (0 <= i < lig_a.n_atoms and 0 <= j < lig_b.n_atoms):
            raise ValueError(f"Mapping pair ({i}, {j}) is out of range")
        ea, eb = lig_a.atoms[i].element, lig_b.atoms[j].element
        if (ea == "H") != (eb == "H"):
            raise ValueError(
                f"Mapping pairs a hydrogen with a heavy atom: {lig_a.atoms[i].name} -> {lig_b.atoms[j].name}"
            )
    bonds_a = {frozenset(b) for b in lig_a.bonds}
    bonds_b = {frozenset(b) for b in lig_b.bonds}
    for i1, i2 in itertools.combinations(mapping, 2):
        in_a = frozenset((i1, i2)) in bonds_a
        in_b = frozenset((mapping[i1], mapping[i2])) in bonds_b
        involves_h = "H" in (lig_a.atoms[i1].element, lig_a.atoms[i2].element)
        if in_a != in_b and (involves_h or not allow_core_bond_changes):
            raise ValueError(
                f"Core atoms {lig_a.atoms[i1].name}-{lig_a.atoms[i2].name} are bonded in only one ligand; "
                "the mapping must preserve the core bond graph"
            )


# --------------------------------------------------------------------------------------
# Writers
# --------------------------------------------------------------------------------------


def improper_potential(ff_prm: str | Path) -> str:
    """``improper_potential`` option of a Q force-field .prm (``periodic`` or ``harmonic``)."""
    for line in _sections(Path(ff_prm)).get("options", []):
        parts = line.split()
        if parts and parts[0] == "improper_potential":
            return parts[1].lower()
    return "harmonic"  # Q's default


def hybrid_type(h: int, state: Literal["A", "B"] = "A") -> str:
    prefix = HYBRID_TYPE_PREFIX_A if state == "A" else HYBRID_TYPE_PREFIX_B
    return f"{prefix}{h + 1}"


class HybridWriter:
    """Writes the qprep inputs and FEP sections for a :class:`HybridTopology`.

    Every hybrid atom gets its own topology atom type (``hya<N>``) carrying the parameters
    of the ligand it comes from (A for core and unique-A atoms, B for unique-B atoms).
    Core atoms whose B parameters differ also get a ``hyb<N>`` type used in state 2.
    """

    def __init__(self, hybrid: HybridTopology, resname: str = "LIG"):
        self.h = hybrid
        self.resname = resname

    # ------------------------------------------------------------------ helpers
    def _vdw_a(self, h: int) -> list[str]:
        atom = self.h.atoms[h]
        if atom.a_idx is not None:
            lig = self.h.lig_a
            return lig.vdw[lig.atoms[atom.a_idx].atom_type]
        lig = self.h.lig_b
        return lig.vdw[lig.atoms[atom.b_idx].atom_type]

    def _vdw_b(self, h: int) -> list[str]:
        atom = self.h.atoms[h]
        lig = self.h.lig_b
        return lig.vdw[lig.atoms[atom.b_idx].atom_type]

    def charges(self, h: int) -> tuple[float, float]:
        atom = self.h.atoms[h]
        qa = self.h.lig_a.atoms[atom.a_idx].charge if atom.a_idx is not None else 0.0
        qb = self.h.lig_b.atoms[atom.b_idx].charge if atom.b_idx is not None else 0.0
        return qa, qb

    def mass(self, h: int) -> float:
        """Lambda-independent topology mass. Unique atoms keep their own mass; core atoms
        take the larger of their two end-state masses."""
        atom = self.h.atoms[h]
        if atom.origin != "core":
            return float(self._vdw_a(h)[5])
        m_a, m_b = float(self._vdw_a(h)[5]), float(self._vdw_b(h)[5])
        return max(m_a, m_b)

    def excluded_pairs(self) -> list[tuple[int, int]]:
        """Every unique-A x unique-B pair (0-based hybrid indices), plus the core pairs
        whose 1-2/1-3 status changes because of a changed core bond
        (:meth:`HybridTopology.bond_change_exclusions`).

        Q already zeroes these pairs in each state because one partner is always ``DUM``,
        but both reference codes exclude them explicitly at every lambda, so we do too.
        """
        uniq_a = [a.index for a in self.h.atoms if a.origin == "A"]
        uniq_b = [a.index for a in self.h.atoms if a.origin == "B"]
        return [(i, j) for i in uniq_a for j in uniq_b] + self.h.bond_change_exclusions()

    def state_types(self, h: int) -> tuple[str, str]:
        atom = self.h.atoms[h]
        if atom.origin == "A":
            return hybrid_type(h), DUMMY_TYPE
        if atom.origin == "B":
            return DUMMY_TYPE, hybrid_type(h)
        same = _round(map(float, self._vdw_a(h))) == _round(map(float, self._vdw_b(h)))
        return hybrid_type(h), hybrid_type(h) if same else hybrid_type(h, "B")

    def topology_types(self) -> list[str]:
        return [hybrid_type(a.index) for a in self.h.atoms]

    def check_type_clashes(self, ff_prm: str | Path) -> None:
        ff_types = {line.split()[0] for line in _sections(Path(ff_prm)).get("atom_types", [])}
        ours = {hybrid_type(a.index) for a in self.h.atoms} | {
            hybrid_type(a.index, "B") for a in self.h.atoms
        }
        clash = ours & ff_types
        if clash:
            raise ValueError(f"Hybrid atom types clash with force-field types: {sorted(clash)}")

    # ------------------------------------------------------------------ .lib
    def lib_text(self) -> str:
        types = self.topology_types()
        lines = [
            f"{{{self.resname}}}    ! hybrid {self.h.lig_a.name} -> {self.h.lig_b.name}",
            "",
        ]
        lines.append("[atoms]")
        for atom in self.h.atoms:
            # Topology charges are those of state 1 (unique-B atoms carry 0), so the topology's
            # net charge is ligand A's; the FEP file sets the per-state charges anyway.
            q = self.charges(atom.index)[0]
            lines.append(f"{atom.index + 1:>4}   {atom.name:<9} {types[atom.index]:<12} {q:>10.4f}")
        lines.append("")
        lines.append("[bonds]")
        for i, j in self.h.bonds:
            lines.append(f"{self.h.atoms[i].name:<9} {self.h.atoms[j].name}")
        lines.append("")
        lines.append("[impropers]")
        for t in self.h.terms["improper"]:
            if not t.changes:
                lines.append("".join(f"{self.h.atoms[x].name:<10}" for x in t.atoms_s1).rstrip())
        lines.append("")
        return "\n".join(lines)

    # ------------------------------------------------------------------ .prm
    def prm_blocks(self) -> dict[str, list[str]]:
        """Ligand blocks for the merged .prm file (keyed like ``QligFEP.change_prm``)."""
        types = self.topology_types()
        blocks: dict[str, list[str]] = {"vdw": [], "bonds": [], "angle": [], "torsion": [], "improper": []}
        for atom in self.h.atoms:
            vals = list(self._vdw_a(atom.index))
            vals[5] = f"{self.mass(atom.index):.4f}"
            blocks["vdw"].append(f"{types[atom.index]:<12}" + "".join(f"{v:>12}" for v in vals))

        def tnames(atoms):
            return "".join(f"{types[x]:<13}" for x in atoms)

        for t in self.h.terms["bond"]:
            p = t.p1 if t.p1 is not None else t.p2
            if p is None:  # never on: keep the connectivity with a zero force constant
                p = (0.0, 1.5)
            blocks["bonds"].append(f"{tnames(t.topology_atoms)}{p[0]:>10.3f}{p[1]:>10.4f}")
        for t in self.h.terms["angle"]:
            p = t.p1 if t.p1 is not None else t.p2
            if p is None:
                p = (0.0, 109.5)
            blocks["angle"].append(tnames(t.topology_atoms) + "".join(f"{v:>10.3f}" for v in p))
        for t in self.h.terms["torsion"]:
            p = t.p1 if t.p1 is not None else t.p2
            comps = list(p) if p else [(0.0, 1.0, 0.0)]
            for n, (fk, mult, phase) in enumerate(comps):
                mult_out = (
                    -mult if n < len(comps) - 1 else mult
                )  # Q: negative multiplicity = more terms follow
                blocks["torsion"].append(
                    f"{tnames(t.topology_atoms)}{fk:>10.4f}{mult_out:>6.1f}{phase:>10.1f}   1.0"
                )
        # qprep matches the four types of an improper in any order, so the entries of one
        # centre share a parameter line. Four decimals: a third of a SMIRNOFF constant needs them.
        written = set()
        for t in self.h.terms["improper"]:
            if t.changes:
                continue
            fk, phase = t.p1
            type_set = tuple(sorted(types[x] for x in t.atoms_s1))
            if type_set in written:
                continue
            written.add(type_set)
            blocks["improper"].append(f"{tnames(t.atoms_s1)}{fk:>10.4f}{phase:>10.1f}")
        return blocks

    def write_merged_prm(self, ff_prm: str | Path, out_path: str | Path, header: str = "") -> None:
        """Copy the force-field .prm and insert the hybrid ligand blocks at the
        ``! Ligand ... parameters`` markers, like :meth:`QligFEP.change_prm`. ``header`` (a
        comment block ending in a newline) is written first."""
        blocks = self.prm_blocks()
        markers = {
            "! Ligand vdW parameters": "vdw",
            "! Ligand bond parameters": "bonds",
            "! Ligand angle parameters": "angle",
            "! Ligand torsion parameters": "torsion",
            "! Ligand improper parameters": "improper",
        }
        out = []
        for line in Path(ff_prm).read_text().splitlines():
            out.append(line)
            key = markers.get(line.strip())
            if key:
                out.extend(blocks[key])
        Path(out_path).write_text(header + "\n".join(out) + "\n")

    def fep_vdw_lines(self) -> list[str]:
        """``[atom_types]`` lines (Q FEP column order) for every type used in the FEP file."""
        lines = []

        def fmt(name, vals):
            # .prm columns: Ri*  Ci  ei  Ri*14  ei14  mass  ->  FEP: Ri* ei Ci ai Ri*14 ei14 mass
            return f"{name:10}{vals[0]:10}{vals[2]:10}{'0':10}{'0':10}{vals[3]:10}{vals[4]:10}{vals[5]:10}"

        for atom in self.h.atoms:
            s1, s2 = self.state_types(atom.index)
            if s1 != DUMMY_TYPE:
                lines.append(fmt(s1, self._vdw_a(atom.index)))
            if s2 != DUMMY_TYPE and s2 != s1:
                lines.append(fmt(s2, self._vdw_b(atom.index)))
        return lines

    # ------------------------------------------------------------------ .pdb
    def pdb_lines(self, atom_offset: int = 0, resnr: int = 1) -> list[str]:
        lines = []
        for atom in self.h.atoms:
            x, y, z = atom.coord if atom.coord is not None else (0.0, 0.0, 0.0)
            name = atom.name if len(atom.name) == 4 else f" {atom.name:<3}"
            element = element_from_name(atom.name)
            lines.append(
                f"HETATM{atom.index + 1 + atom_offset:>5} {name:<4} {self.resname:>3} {resnr:>5}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}"
            )
        return lines

    # ------------------------------------------------------------------ FEP file
    def fep_bonded_sections(self, topo_offset: int) -> str:
        """``[bond_types]`` ... ``[change_impropers]`` and ``[shake_constraints]``.

        ``topo_offset`` converts 0-based hybrid indices into topology atom numbers
        (topology number = hybrid index + 1 + offset).
        """
        h = self.h

        def topo(x):
            return x + 1 + topo_offset

        def registry():
            ids: dict = {}

            def code(p):
                if p is None:
                    return 0
                if p not in ids:
                    ids[p] = len(ids) + 1
                return ids[p]

            return ids, code

        out: list[str] = []
        # bonds
        bond_ids, bcode = registry()
        bond_lines, shake_lines = [], []
        for t in h.terms["bond"]:
            if not t.changes:
                continue
            i, j = t.atoms_s1
            bond_lines.append(f"{topo(i):>6}{topo(j):>6}{bcode(t.p1):>6}{bcode(t.p2):>6}")
            if "H" in (element_from_name(h.atoms[i].name), element_from_name(h.atoms[j].name)):
                # Q does not SHAKE redefined bonds: constrain X-H bonds explicitly.
                r1 = t.p1[1] if t.p1 is not None else t.p2[1]
                r2 = t.p2[1] if t.p2 is not None else t.p1[1]
                shake_lines.append(f"{topo(i):>6}{topo(j):>6}{r1:>10.4f}{r2:>10.4f}")
        if bond_lines:
            out.append("[bond_types]")
            out += [f"{n:>4}{p[0]:>12.3f}{p[1]:>10.4f}" for p, n in bond_ids.items()]
            out += ["", "[change_bonds]"] + bond_lines + [""]

        # angles
        ang_ids, acode = registry()
        ang_lines = []
        for t in h.terms["angle"]:
            if not t.changes:
                continue
            i, j, k = t.atoms_s1
            ang_lines.append(f"{topo(i):>6}{topo(j):>6}{topo(k):>6}{acode(t.p1):>6}{acode(t.p2):>6}")
        if ang_lines:
            out.append("[angle_types]")
            out += [f"{n:>4}" + "".join(f"{v:>12.3f}" for v in p) for p, n in ang_ids.items()]
            out += ["", "[change_angles]"] + ang_lines + [""]

        # torsions (+ periodic impropers expressed as torsions)
        tor_ids, tcode = registry()
        tor_lines = []
        for t in h.terms["torsion"]:
            if not t.changes:
                continue
            for c1, c2 in _pair_torsion_components(t.p1, t.p2):
                atoms = "".join(f"{topo(x):>6}" for x in t.atoms_s1)
                tor_lines.append(f"{atoms}{tcode(c1):>6}{tcode(c2):>6}")
        imp_ids, icode = registry()
        imp_lines = []
        for t in h.terms["improper"]:
            if not t.changes:
                continue
            if self.h.periodic_impropers:
                # k(1+cos(2 phi - phi0)) == Q-torsion with multiplicity 2. Each state uses its
                # own atom order; the term is absent from the topology (.lib) altogether.
                for atoms_t, p, first in ((t.atoms_s1, t.p1, True), (t.atoms_s2, t.p2, False)):
                    if p is None:
                        continue
                    comp = _round((p[0], 2.0, p[1]))
                    codes = (tcode(comp), 0) if first else (0, tcode(comp))
                    atoms = "".join(f"{topo(x):>6}" for x in atoms_t)
                    tor_lines.append(f"{atoms}{codes[0]:>6}{codes[1]:>6}")
            else:
                for atoms_t, p, first in ((t.atoms_s1, t.p1, True), (t.atoms_s2, t.p2, False)):
                    if p is None:
                        continue
                    codes = (icode(p), 0) if first else (0, icode(p))
                    atoms = "".join(f"{topo(x):>6}" for x in atoms_t)
                    imp_lines.append(f"{atoms}{codes[0]:>6}{codes[1]:>6}")
        if tor_lines:
            out.append("[torsion_types]")
            out += [f"{n:>4}{p[0]:>12.4f}{p[1]:>6.1f}{p[2]:>10.1f}" for p, n in tor_ids.items()]
            out += ["", "[change_torsions]"] + tor_lines + [""]
        if imp_lines:
            out.append("[improper_types]")
            out += [f"{n:>4}{p[0]:>12.3f}{p[1]:>10.1f}" for p, n in imp_ids.items()]
            out += ["", "[change_impropers]"] + imp_lines + [""]
        if shake_lines:
            out += ["[shake_constraints]"] + shake_lines + [""]
        excluded = self.excluded_pairs()
        if excluded:
            out.append("[excluded_pairs]")
            out += [f"{topo(i):>6}{topo(j):>6}     1     1" for i, j in excluded]
            out.append("")
        return "\n".join(out)


def _pair_torsion_components(p1, p2) -> list[tuple]:
    """Pair the Fourier components of two torsions by multiplicity, one FEP line each."""
    c1 = list(p1 or [])
    c2 = list(p2 or [])
    lines = []
    for comp in list(c1):
        match = next((c for c in c2 if c[1] == comp[1]), None)
        if match is not None:
            c2.remove(match)
        lines.append((comp, match))
    lines += [(None, comp) for comp in c2]
    return lines


# --------------------------------------------------------------------------------------
# Dummy groups
# --------------------------------------------------------------------------------------


@dataclass
class DummyGroup:
    """Unique atoms of one ligand hanging from one core atom, the ``bond_anchor`` (j).

    ``angle_anchor`` (k) is a core neighbour of j whose bond to j exists in both ligands,
    or ``None`` if j has no such neighbour.
    """

    side: Literal["A", "B"]
    atoms: frozenset[int]
    bond_anchor: int
    angle_anchor: int | None


def _fragments(atoms: set[int], adj: list[set[int]]) -> list[set[int]]:
    """Connected fragments of ``atoms`` in the bond graph ``adj``, lowest atom index first."""
    fragments, left = [], set(atoms)
    while left:
        fragment, todo = set(), [min(left)]
        while todo:
            x = todo.pop()
            if x not in fragment:
                fragment.add(x)
                todo.extend(adj[x] & left - fragment)
        left -= fragment
        fragments.append(fragment)
    return fragments


def find_dummy_groups(hybrid: HybridTopology) -> list[DummyGroup]:
    """Partition the unique atoms of both ligands into dummy groups and pick their anchors.

    For each ligand, the unique atoms are split into the fragments that remain connected once
    the core is removed. A fragment is anchored on its core neighbour with the lowest index in
    that ligand, and fragments with the same anchor form one group. The angle anchor is the
    first core neighbour of the bond anchor, in the order of that ligand's bond list, whose
    bond to it exists in both ligands. The choice among several possible anchors is arbitrary.
    """
    hadj = adjacency(hybrid.n_atoms, hybrid.bonds)
    core = set(hybrid.core_hybrid_indices())
    shared_bonds = {frozenset(hybrid.a2h[x] for x in b) for b in hybrid.lig_a.bonds} & {
        frozenset(hybrid.b2h[x] for x in b) for b in hybrid.lig_b.bonds
    }
    groups: list[DummyGroup] = []
    for side, lig, to_h in (("A", hybrid.lig_a, hybrid.a2h), ("B", hybrid.lig_b, hybrid.b2h)):
        ligand_index = {h: i for i, h in to_h.items()}
        unique = {a.index for a in hybrid.atoms if a.origin == side}
        members: dict[int, set[int]] = {}
        for fragment in _fragments(unique, hadj):
            attachments = sorted(set().union(*(hadj[x] for x in fragment)) & core, key=ligand_index.get)
            if not attachments:
                raise ValueError(
                    f"Unique atoms {sorted(fragment)} of ligand {side} are not bonded to the core; "
                    "the hybrid would be disconnected"
                )
            if len(attachments) > 1:
                logger.debug(
                    f"Dummy group {sorted(fragment)} ({side}) has several core neighbours {attachments}; "
                    f"anchoring on {attachments[0]} only"
                )
            members.setdefault(attachments[0], set()).update(fragment)
        for anchor in sorted(members):
            angle_anchor = None
            for bond in lig.bonds:
                if ligand_index[anchor] not in bond:
                    continue
                k = to_h[bond[1] if bond[0] == ligand_index[anchor] else bond[0]]
                if k in core and frozenset((anchor, k)) in shared_bonds:
                    angle_anchor = k
                    break
            if angle_anchor is None:
                logger.warning(f"Dummy group anchored on hybrid atom {anchor + 1} has no angle anchor")
            groups.append(DummyGroup(side, frozenset(members[anchor]), anchor, angle_anchor))
    return groups


def keep_dummy_term(hybrid: HybridTopology, kind: str, atoms: tuple[int, ...]) -> bool:
    """Whether a bonded term with unique atoms is kept in the state where they are dummies.

    Kept, for a dummy group D with bond anchor j and angle anchor k:

    * bonds, angles and impropers entirely inside D + {j};
    * angles i-j-k with i in D.

    Dropped: every proper torsion, any other term reaching the core, and any term spanning
    two dummy groups.
    """
    if kind == "torsion":
        return False
    dummies = {x for x in atoms if hybrid.origin(x) != "core"}
    group = next((g for g in hybrid.dummy_groups if dummies <= g.atoms), None)
    if group is None:
        return False
    core_part = set(atoms) - dummies
    if core_part <= {group.bond_anchor}:
        return True
    return (
        kind == "angle"
        and atoms[1] == group.bond_anchor
        and group.angle_anchor is not None
        and core_part == {group.bond_anchor, group.angle_anchor}
    )
