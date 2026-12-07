"""Hybrid (dual) topology built from an :class:`AlchemicalTopologyDiff`, with self-checks.

Q evaluates bonded terms from the *topology* atom types, which are fixed for all lambda,
unless the FEP file explicitly switches them (``[change_bonds]``, ``[change_angles]``,
``[change_torsions]``, ``[change_impropers]``). Charges, vdW types and soft-core are
switched per state by the FEP file. So a hybrid reproduces an endpoint Hamiltonian only if

1. every endpoint atom has that endpoint's charge and vdW type in the matching FEP state,
   and the other endpoint's unique atoms are dummies (charge 0, ``DUM`` type, excluded
   from each other);
2. every bonded term of the endpoint is present with that endpoint's parameters --
   either because the topology type gives those parameters, or because the FEP file
   switches them;
3. every *extra* bonded term (one the endpoint does not have) involves at least one dummy
   atom and couples the dummies to the real system only in a way that factorizes out of
   the partition function. Terms that bind a dummy group to more than one real atom
   (multi-anchor junctions, e.g. a Pro ring left as a ghost) or that span both dummy
   groups (cross-branch) do not factorize in general and must be removed or corrected.

:class:`HybridTopology` makes those three checks explicit so a builder (QresFEP's current
one or a future generic one) can be judged on them before any simulation runs.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

from .diff import AlchemicalTopologyDiff, Change
from .forcefield import QForceField
from .state import TERM_KINDS, _orient

DUMMY = "DUM"


@dataclass
class EndpointCheck:
    """How far the hybrid at one end is from that end's own Hamiltonian."""

    side: str  # "A" or "B"
    nonbonded_mismatch: dict[str, tuple] = field(default_factory=dict)  # hid -> (hybrid, endpoint)
    missing_terms: dict[str, list] = field(default_factory=dict)  # endpoint terms absent from hybrid
    parameter_mismatch: dict[str, dict] = field(default_factory=dict)  # same term, other params
    switched_terms: dict[str, dict] = field(default_factory=dict)  # mismatches the FEP must switch
    dummy_terms: dict[str, list] = field(default_factory=dict)  # extra terms touching dummies
    real_extra_terms: dict[str, list] = field(default_factory=dict)  # extra terms among real atoms

    @property
    def n_mismatches(self) -> int:
        return (sum(len(v) for v in self.parameter_mismatch.values())
                + sum(len(v) for v in self.missing_terms.values())
                + sum(len(v) for v in self.real_extra_terms.values()))

    @property
    def exact(self) -> bool:
        """True when the hybrid reproduces the endpoint with no FEP bonded switching."""
        return not (self.nonbonded_mismatch or any(self.missing_terms.values())
                    or any(self.parameter_mismatch.values()) or any(self.real_extra_terms.values()))

    @property
    def exact_with_switching(self) -> bool:
        """True when the only differences are bonded terms the FEP file can switch."""
        return not (self.nonbonded_mismatch or any(self.missing_terms.values())
                    or any(self.real_extra_terms.values()))


@dataclass
class DummyJunction:
    """How one dummy group (the other end's unique atoms) hangs on the real system."""

    side: str  # the endpoint at which these atoms are dummies
    atoms: frozenset[str]
    anchors: frozenset[str]
    coupling_terms: dict[str, list]  # bonded terms with >=1 dummy and >=2 real atoms

    @property
    def kind(self) -> str:
        return {1: "terminal", 2: "dual", 3: "triple"}.get(len(self.anchors), f"{len(self.anchors)}-anchor")


@dataclass
class HybridTopology:
    diff: AlchemicalTopologyDiff
    ff: QForceField
    common_type: str = "A"  # "A", "B" or "auto" (see from_diff)
    zeroed: dict[str, set] = field(default_factory=dict)  # bonded terms removed from the hybrid
    type_choice: dict[str, str] = field(default_factory=dict)  # hid -> "A"/"B" for changed atoms

    @classmethod
    def from_diff(cls, diff, ff, *, cross_branch="all", common_type="A") -> "HybridTopology":
        """``cross_branch``: ``all`` zeroes every cross-branch angle/torsion; ``qresfep``
        zeroes what QresFEP's FEP files remove (``_zero_angles``/``_zero_torsions``: every
        cross-branch angle through CA, and every torsion X-CB-CA-y whose X is a chi1 atom
        of :func:`QligFEP.amino_acids.chi1_atoms`, CB hydrogens included -- for canonical
        residues that is every cross-branch torsion, so it equals ``all``; confirmed in
        the engine by the endpoint-energy harness); ``none`` keeps them.

        ``common_type``: which endpoint's atom type a mapped atom with A/B types carries
        in the topology (bonded parameters follow it). ``auto`` tries every A/B choice for
        the changed atoms and keeps the one with the fewest endpoint mismatches, i.e.
        the fewest bonded terms the FEP file must switch (QresFEP's fixed rule -- the
        non-Gly CA type -- is what ``auto`` finds for Gly mutations)."""
        h = cls(diff, ff, common_type=common_type)
        if cross_branch == "all":
            h.zeroed = {k: set(v) for k, v in diff.cross_branch.items()}
        elif cross_branch == "qresfep":
            h.zeroed = {"angles": set(diff.cross_branch["angles"]),
                        "torsions": {t for t in diff.cross_branch["torsions"]
                                     if h._qresfep_zeroes(t)}}
        elif cross_branch == "none":
            h.zeroed = {"angles": set(), "torsions": set()}
        else:
            raise ValueError(cross_branch)
        changed = [x for x, d in diff.atoms.items()
                   if d.change is Change.A_B_PARAMETER_CHANGE and d.a[0] != d.b[0]]
        if common_type == "auto":
            best = None
            for choice in itertools.product("AB", repeat=len(changed)):
                h.type_choice = dict(zip(changed, choice))
                cost = sum(h.check_endpoint(side).n_mismatches for side in "AB")
                if best is None or cost < best[0]:
                    best = (cost, dict(h.type_choice))
            h.type_choice = best[1] if best else {}
        else:
            h.type_choice = {x: common_type for x in changed}
        return h

    def _qresfep_zeroes(self, torsion: tuple[str, ...]) -> bool:
        """Whether QresFEP's ``_zero_torsions`` removes this cross-branch torsion: one
        end is a chi1 atom (bonded to CB, hydrogens included) of its own side chain."""
        from QligFEP.amino_acids import chi1_atoms

        a_name, b_name = self._endpoint_names()
        a_res, b_res = self.diff.state_a.provenance.get("residue"), self.diff.state_b.provenance.get("residue")
        for end in (torsion[0], torsion[-1]):
            if end in b_name and end.startswith("b:") and b_name[end] in chi1_atoms(b_res or ""):
                return True
            if end in a_name and not end.startswith("b:") and end in chi1_atoms(a_res or ""):
                return True
        return False

    # -- atoms -------------------------------------------------------------------------

    def _endpoint_names(self):
        d = self.diff
        b_to_a = d.mapping.b_to_a
        a_name = {h: h for h in d.atoms if not h.startswith("b:")}
        b_name = {b_to_a.get(n, f"b:{n}"): n for n in d.state_b.atoms}
        return a_name, {h: n for h, n in b_name.items()}

    def _element(self, hid: str) -> str:
        a_name, b_name = self._endpoint_names()
        if hid in a_name:
            return self.diff.state_a.atoms[a_name[hid]].element
        return self.diff.state_b.atoms[b_name[hid]].element

    def topology_type(self, hid: str) -> str:
        d = self.diff.atoms[hid]
        if d.change is Change.A_ONLY:
            return d.a[0]
        if d.change is Change.B_ONLY:
            return d.b[0]
        return (d.a if self.type_choice.get(hid, "A") == "A" else d.b)[0]

    def state_nonbonded(self, side: str) -> dict[str, tuple[str, float]]:
        """(vdW type, charge) of every hybrid atom in the pure endpoint state."""
        out = {}
        for hid, d in self.diff.atoms.items():
            own = d.a if side == "A" else d.b
            out[hid] = own if own is not None else (DUMMY, 0.0)
        return out

    # -- bonded terms of the hybrid graph -------------------------------------------------

    def bonded_terms(self) -> dict[str, dict[tuple[str, ...], object]]:
        """Every term qprep would generate from the union graph, with topology-type params."""
        d = self.diff
        a_name, b_name = self._endpoint_names()
        b_to_a = d.mapping.b_to_a
        bonds = {frozenset(b) for b in d.state_a.bonds}
        bonds |= {frozenset(b_to_a.get(n, f"b:{n}") for n in b) for b in d.state_b.bonds}
        adj: dict[str, set[str]] = {}
        for x, y in (tuple(b) for b in bonds):
            adj.setdefault(x, set()).add(y)
            adj.setdefault(y, set()).add(x)
        site = {h for h in d.atoms if not h.lstrip("b:").startswith(("-", "+"))}

        def types(key):
            return tuple(self.topology_type(h) for h in key)

        def resolve(lookup, key):
            value = lookup(types(key))
            return value if value is not None else ("UNRESOLVED", types(key))

        angles, torsions = set(), set()
        for j, nbrs in adj.items():
            for i in nbrs:
                for k in nbrs:
                    if i < k:
                        angles.add(_orient((i, j, k)))
        for bond in bonds:
            j, k = tuple(bond)
            for i in adj[j] - {k}:
                for l in adj[k] - {j}:
                    if i != l:
                        torsions.add(_orient((i, j, k, l)))
        terms = {
            "bonds": {tuple(sorted(b)): resolve(self.ff.bond, tuple(sorted(b))) for b in bonds},
            "angles": {t: resolve(self.ff.angle, t) for t in angles},
            "torsions": {t: resolve(self.ff.torsion, t) for t in torsions},
            "impropers": {k: resolve(self.ff.improper, k) for k in d.terms["impropers"]},
        }
        terms = {kind: {k: v for k, v in ts.items() if any(h in site for h in k)
                        and k not in self.zeroed.get(kind, set())}
                 for kind, ts in terms.items()}
        return terms

    # -- checks ----------------------------------------------------------------------------

    def check_endpoint(self, side: str) -> EndpointCheck:
        d = self.diff
        hybrid = self.bonded_terms()
        dummies = {h for h, x in d.atoms.items()
                   if x.change is (Change.B_ONLY if side == "A" else Change.A_ONLY)}
        endpoint = {kind: {k: v.a if side == "A" else v.b for k, v in d.terms[kind].items()
                           if v.change in (Change.COMMON, Change.A_B_PARAMETER_CHANGE)
                           or v.change is (Change.A_ONLY if side == "A" else Change.B_ONLY)}
                    for kind in TERM_KINDS}
        out = EndpointCheck(side)
        for kind in TERM_KINDS:
            want, have = endpoint[kind], hybrid[kind]
            out.missing_terms[kind] = sorted(set(want) - set(have), key=str)
            mism = {k: (have[k], want[k]) for k in set(want) & set(have) if have[k] != want[k]}
            out.parameter_mismatch[kind] = mism
            out.switched_terms[kind] = dict(mism)
            extra = set(have) - set(want)
            out.dummy_terms[kind] = sorted((k for k in extra if set(k) & dummies), key=str)
            out.real_extra_terms[kind] = sorted((k for k in extra if not set(k) & dummies), key=str)
        own = self.state_nonbonded(side)
        for hid, value in own.items():
            if hid in dummies and value != (DUMMY, 0.0):
                out.nonbonded_mismatch[hid] = (value, (DUMMY, 0.0))
        return out

    def dummy_junctions(self, side: str) -> list[DummyJunction]:
        """Dummy groups at endpoint ``side`` and the real atoms they are bonded to."""
        d = self.diff
        only = Change.B_ONLY if side == "A" else Change.A_ONLY
        hybrid = self.bonded_terms()
        out = []
        for branch in d.branches:
            if branch.side != ("B" if side == "A" else "A"):
                continue
            coupling = {kind: sorted((k for k in hybrid[kind]
                                      if set(k) & branch.atoms
                                      and sum(1 for h in k if d.atoms[h].change is not only) >= 2),
                                     key=str)
                        for kind in ("angles", "torsions", "impropers")}
            out.append(DummyJunction(side, branch.atoms, branch.anchors, coupling))
        return out
