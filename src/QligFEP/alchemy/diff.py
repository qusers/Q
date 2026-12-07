"""What changes between two endpoint Hamiltonians, given an atom mapping.

Every atom, bonded term and exclusion / 1-4 relation of the site is classified as

* ``COMMON`` -- present in both endpoints with identical parameters,
* ``A_ONLY`` / ``B_ONLY`` -- present in one endpoint only,
* ``A_B_PARAMETER_CHANGE`` -- present in both, with different parameters.

Besides the endpoint terms the diff reports what a *hybrid* (dual) topology built from
the union graph would add that neither endpoint has: angles and torsions spanning an
A-only and a B-only atom ("cross-branch" terms that must be zeroed), and A-only x B-only
atom pairs that must be excluded from nonbonded interactions. It also reports stereo
labels that change on mapped atoms but are not encoded by any changing term, branches
that attach to the common core at more than one atom (ring closure), and bonds between
common atoms that exist in one endpoint only.

Hybrid atom ids: common and A-only atoms keep their A name; B-only atoms are ``b:<name>``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

from .mapping import AtomMapping
from .state import TERM_KINDS, ChemicalState, _orient

#: Site atoms that make up the peptide backbone chain and its direct substituents.
BACKBONE = frozenset({"N", "H", "CA", "HA", "HA2", "HA3", "C", "O"})
_CHAIN = frozenset({"N", "CA", "C", "-C", "+N"})


class Change(str, Enum):
    COMMON = "COMMON"
    A_ONLY = "A_ONLY"
    B_ONLY = "B_ONLY"
    A_B_PARAMETER_CHANGE = "A_B_PARAMETER_CHANGE"


@dataclass
class TermDiff:
    change: Change
    a: object = None  # parameters (or relation / (type, charge)) in A
    b: object = None


@dataclass
class Branch:
    side: str  # "A" or "B"
    atoms: frozenset[str]  # hybrid ids
    anchors: frozenset[str]  # common atoms the branch is bonded to


@dataclass
class AlchemicalTopologyDiff:
    state_a: ChemicalState
    state_b: ChemicalState
    mapping: AtomMapping
    atoms: dict[str, TermDiff] = field(default_factory=dict)
    terms: dict[str, dict[tuple[str, ...], TermDiff]] = field(default_factory=dict)
    pairs: dict[frozenset[str], TermDiff] = field(default_factory=dict)
    cross_branch: dict[str, set[tuple[str, ...]]] = field(default_factory=dict)
    cross_branch_pairs: set[frozenset[str]] = field(default_factory=set)
    branches: list[Branch] = field(default_factory=list)
    core_bond_changes: dict[tuple[str, str], Change] = field(default_factory=dict)
    stereo_changes: dict[str, tuple[str, str]] = field(default_factory=dict)
    unencoded_stereo: set[str] = field(default_factory=set)

    # -- construction -------------------------------------------------------------

    @classmethod
    def compute(cls, state_a: ChemicalState, state_b: ChemicalState, mapping: AtomMapping):
        mapping.validate(state_a, state_b, allow_element_change=True)
        diff = cls(state_a, state_b, mapping)
        b_to_a = mapping.b_to_a
        hid_a = {n: n for n in state_a.atoms}
        hid_b = {n: b_to_a.get(n, f"b:{n}") for n in state_b.atoms}
        common = set(mapping.a_to_b)

        # atoms
        for name, atom in state_a.atoms.items():
            if name in mapping.a_to_b:
                other = state_b.atoms[mapping.a_to_b[name]]
                same = (atom.type, atom.charge) == (other.type, other.charge)
                diff.atoms[name] = TermDiff(
                    Change.COMMON if same else Change.A_B_PARAMETER_CHANGE,
                    (atom.type, atom.charge), (other.type, other.charge))
            else:
                diff.atoms[name] = TermDiff(Change.A_ONLY, (atom.type, atom.charge), None)
        for name, atom in state_b.atoms.items():
            if name not in b_to_a:
                diff.atoms[hid_b[name]] = TermDiff(Change.B_ONLY, None, (atom.type, atom.charge))

        # bonded terms
        for kind in TERM_KINDS:
            a_terms = {cls._key(kind, tuple(hid_a[n] for n in k)): v for k, v in state_a.terms[kind].items()}
            b_terms = {cls._key(kind, tuple(hid_b[n] for n in k)): v for k, v in state_b.terms[kind].items()}
            diff.terms[kind] = {k: cls._classify(a_terms.get(k), b_terms.get(k), k in a_terms, k in b_terms)
                                for k in a_terms.keys() | b_terms.keys()}

        # exclusion / 1-4 relations (only pairs in which both atoms exist in both ends compare)
        a_rel = {frozenset(hid_a[n] for n in p): s for p, s in state_a.pair_relations().items()}
        b_rel = {frozenset(hid_b[n] for n in p): s for p, s in state_b.pair_relations().items()}
        for pair in a_rel.keys() | b_rel.keys():
            both_exist = all(diff.atoms[h].change not in (Change.A_ONLY, Change.B_ONLY) for h in pair)
            ra, rb = a_rel.get(pair), b_rel.get(pair)
            if both_exist:
                change = Change.COMMON if ra == rb else Change.A_B_PARAMETER_CHANGE
            else:
                change = Change.A_ONLY if rb is None else Change.B_ONLY
            diff.pairs[pair] = TermDiff(change, ra, rb)

        diff._hybrid_artifacts(hid_a, hid_b)
        diff._branches(hid_a, hid_b, common)
        diff._stereo(hid_a)
        return diff

    @staticmethod
    def _key(kind, key):
        return tuple(sorted(key)) if kind == "bonds" else _orient(key)

    @staticmethod
    def _classify(a, b, in_a, in_b) -> TermDiff:
        if in_a and in_b:
            return TermDiff(Change.COMMON if a == b else Change.A_B_PARAMETER_CHANGE, a, b)
        return TermDiff(Change.A_ONLY if in_a else Change.B_ONLY, a, b)

    def _side(self, hid: str) -> Change:
        return self.atoms[hid].change

    def _hybrid_artifacts(self, hid_a, hid_b) -> None:
        """Terms and pairs the union (hybrid) graph creates that neither endpoint has."""
        bonds = {frozenset(hid_a[n] for n in b) for b in self.state_a.bonds}
        bonds |= {frozenset(hid_b[n] for n in b) for b in self.state_b.bonds}
        adj: dict[str, set[str]] = {}
        for a, b in (tuple(x) for x in bonds):
            adj.setdefault(a, set()).add(b)
            adj.setdefault(b, set()).add(a)

        def crosses(key):
            sides = {self._side(h) for h in key}
            return Change.A_ONLY in sides and Change.B_ONLY in sides

        angles, torsions = set(), set()
        for j, nbrs in adj.items():
            for i in nbrs:
                for k in nbrs:
                    if i < k and crosses((i, j, k)):
                        angles.add(_orient((i, j, k)))
        for bond in bonds:
            j, k = tuple(bond)
            for i in adj[j] - {k}:
                for l in adj[k] - {j}:
                    if i != l and crosses((i, j, k, l)):
                        torsions.add(_orient((i, j, k, l)))
        self.cross_branch = {"angles": angles, "torsions": torsions}
        a_only = [h for h, d in self.atoms.items() if d.change is Change.A_ONLY]
        b_only = [h for h, d in self.atoms.items() if d.change is Change.B_ONLY]
        self.cross_branch_pairs = {frozenset((x, y)) for x in a_only for y in b_only}

    def _branches(self, hid_a, hid_b, common) -> None:
        """Connected endpoint-only fragments and the common atoms they hang from."""
        for side, state, hid, only in (("A", self.state_a, hid_a, Change.A_ONLY),
                                       ("B", self.state_b, hid_b, Change.B_ONLY)):
            members = {n for n in state.atoms if self.atoms[hid[n]].change is only}
            seen: set[str] = set()
            for start in sorted(members):
                if start in seen:
                    continue
                comp, stack = set(), [start]
                while stack:
                    node = stack.pop()
                    if node in comp:
                        continue
                    comp.add(node)
                    stack.extend(state.neighbours(node) & members)
                seen |= comp
                anchors = {hid[x] for n in comp for x in state.neighbours(n) if x not in members}
                self.branches.append(Branch(side, frozenset(hid[n] for n in comp), frozenset(anchors)))
        # bonds between two common atoms present in one endpoint only
        for key, d in self.terms["bonds"].items():
            if d.change in (Change.A_ONLY, Change.B_ONLY) and all(
                    self.atoms[h].change not in (Change.A_ONLY, Change.B_ONLY) for h in key):
                self.core_bond_changes[key] = d.change

    def _stereo(self, hid_a) -> None:
        for a, b in self.mapping.a_to_b.items():
            la, lb = self.state_a.stereo.get(a), self.state_b.stereo.get(b)
            if la and lb and la != lb:
                self.stereo_changes[a] = (la, lb)
                encoded = any(
                    d.change is not Change.COMMON and a in key
                    for kind in ("impropers", "torsions") for key, d in self.terms[kind].items())
                if not encoded:
                    self.unencoded_stereo.add(a)

    # -- reporting ------------------------------------------------------------------

    def of(self, kind: str, change: Change) -> list:
        source = self.atoms if kind == "atoms" else self.pairs if kind == "pairs" else self.terms[kind]
        return sorted((k for k, d in source.items() if d.change is change), key=str)

    def counts(self) -> dict[str, dict[str, int]]:
        out = {}
        for kind in ("atoms", *TERM_KINDS, "pairs"):
            out[kind] = {c.value: len(self.of(kind, c)) for c in Change}
        return out

    def suggest_topology_class(self) -> tuple[str, list[str]]:
        """Benchmark taxonomy class (T1-T5) implied by the diff, with the reasons.

        T0 is a provenance label (canonical QresFEP regression), not something the diff
        can tell apart from T1; T6/T7 are application/stress labels.
        """
        reasons = []
        chain_change = [k for k in self.core_bond_changes if set(k) <= _CHAIN]
        if chain_change:
            return "T5", [f"backbone-chain bond {k} exists in {c.value} only"
                          for k, c in self.core_bond_changes.items() if k in chain_change]
        multi = [b for b in self.branches if len(b.anchors) > 1]
        if self.core_bond_changes or multi:
            reasons += [f"core bond {k} {c.value}" for k, c in self.core_bond_changes.items()]
            reasons += [f"{b.side}-only branch anchored at {sorted(b.anchors)} (ring closure onto core)"
                        for b in multi]
            return "T4", reasons
        if self.stereo_changes:
            reasons += [f"stereo {a}: {la}->{lb}" + (" NOT encoded by any changing term"
                                                     if a in self.unencoded_stereo else "")
                        for a, (la, lb) in self.stereo_changes.items()]
            return "T2", reasons
        backbone_changes = [h for h, d in self.atoms.items()
                            if d.change is Change.A_B_PARAMETER_CHANGE and h in BACKBONE | {"-C", "+N"}]
        if backbone_changes:
            return "T3", [f"mapped backbone atom {h}: {self.atoms[h].a} -> {self.atoms[h].b}"
                          for h in backbone_changes]
        return "T1", ["only branch atoms appear/disappear; mapped core unchanged"]

    def report(self) -> str:
        cls, reasons = self.suggest_topology_class()
        lines = [f"{self.state_a.name} -> {self.state_b.name}  [mapping: {self.mapping.policy}]",
                 f"suggested topology class: {cls}"] + [f"  - {r}" for r in reasons]
        for kind, row in self.counts().items():
            lines.append(f"{kind:10s} " + "  ".join(f"{k}={v}" for k, v in row.items()))
        for kind in ("atoms", *TERM_KINDS):
            for key in self.of(kind, Change.A_B_PARAMETER_CHANGE):
                d = (self.atoms if kind == "atoms" else self.terms[kind])[key]
                lines.append(f"  changed {kind[:-1]:9s} {key}: {d.a} -> {d.b}")
        for key in self.of("pairs", Change.A_B_PARAMETER_CHANGE):
            d = self.pairs[key]
            def rel(sep):
                return f"1-{sep + 1}" if sep else "nonbonded"
            lines.append(f"  changed relation {tuple(sorted(key))}: {rel(d.a)} -> {rel(d.b)}")
        lines.append(f"cross-branch hybrid terms: {len(self.cross_branch['angles'])} angles, "
                     f"{len(self.cross_branch['torsions'])} torsions; "
                     f"{len(self.cross_branch_pairs)} A-only x B-only pairs to exclude")
        for b in self.branches:
            lines.append(f"  {b.side}-only branch of {len(b.atoms)} atoms anchored at {sorted(b.anchors)}")
        return "\n".join(lines)
