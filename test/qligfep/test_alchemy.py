"""Tests for the generic alchemical topology model (QresFEP-X design cases)."""

from __future__ import annotations

import itertools
from dataclasses import replace

import pytest

from QligFEP.alchemy import (
    AlchemicalTopologyDiff,
    AtomMapping,
    Change,
    ChemicalState,
    MappingError,
    QForceField,
)
from QligFEP.alchemy.hybrid import HybridTopology
from QligFEP.qresfep import QresFEP

CANONICAL = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HID", "HIE", "HIP", "ILE",
             "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"]


@pytest.fixture(scope="module")
def ff():
    return QForceField.named("OPLSAAM")


@pytest.fixture(scope="module")
def states(ff):
    return {r: ChemicalState.from_q_residue(ff, r) for r in CANONICAL}


def dual(states, a, b):
    sa, sb = states[a], states[b]
    return AlchemicalTopologyDiff.compute(sa, sb, AtomMapping.qresfep_dual_topology(sa, sb))


# -- endpoint states --------------------------------------------------------------------


class TestEndpointStates:
    @pytest.mark.parametrize("residue", CANONICAL)
    def test_every_term_resolves(self, states, residue):
        for kind, terms in states[residue].terms.items():
            unresolved = [k for k, v in terms.items() if isinstance(v, tuple) and v and v[0] == "UNRESOLVED"]
            assert not unresolved, f"{residue} {kind}: {unresolved}"

    @pytest.mark.parametrize("residue", CANONICAL)
    def test_site_charge_is_integral(self, states, residue):
        q = sum(a.charge for a in states[residue].atoms.values() if a.site)
        assert q == pytest.approx(round(q), abs=1e-6)

    def test_terms_reach_across_the_peptide_bonds(self, states):
        torsions = states["ALA"].terms["torsions"]
        assert any("-C" in t and "N" in t for t in torsions)  # phi side
        assert any("+N" in t and "C" in t for t in torsions)  # psi side

    def test_proline_closes_its_ring_onto_backbone_nitrogen(self, states):
        assert frozenset(("N", "CD")) in states["PRO"].bonds
        assert "H" not in states["PRO"].atoms


# -- mapping ----------------------------------------------------------------------------


class TestAtomMapping:
    def test_dual_topology_shares_only_the_backbone(self, states):
        m = AtomMapping.qresfep_dual_topology(states["LEU"], states["ALA"])
        assert {n for n in m.a_to_b if not n.startswith(("-", "+"))} == {"N", "H", "CA", "HA", "C", "O"}

    def test_glycine_does_not_share_ha(self, states):
        m = AtomMapping.qresfep_dual_topology(states["ASN"], states["GLY"])
        assert "HA" not in m.a_to_b

    def test_non_injective_mapping_is_refused(self, states):
        m = AtomMapping.qresfep_dual_topology(states["LEU"], states["ALA"])
        bad = AtomMapping({**m.a_to_b, "CB": "CA"})
        with pytest.raises(MappingError, match="injective"):
            bad.validate(states["LEU"], states["ALA"])

    def test_context_must_be_mapped(self, states):
        with pytest.raises(MappingError, match="context atom"):
            AtomMapping({"CA": "CA"}).validate(states["LEU"], states["ALA"])

    def test_element_change_is_refused_by_default(self, states):
        m = AtomMapping.qresfep_dual_topology(states["SER"], states["CYS"])
        bad = AtomMapping({**m.a_to_b, "OG": "SG"})
        with pytest.raises(MappingError, match="element"):
            bad.validate(states["SER"], states["CYS"])


# -- the four design cases ------------------------------------------------------------------


class TestCanonicalBranchReplacement:
    def test_leu_to_ala_is_backbone_invariant(self, states):
        d = dual(states, "LEU", "ALA")
        assert d.suggest_topology_class()[0] == "T1"
        assert not d.of("atoms", Change.A_B_PARAMETER_CHANGE)
        assert [sorted(b.anchors) for b in d.branches] == [["CA"], ["CA"]]

    def test_cross_branch_terms_through_ca(self, states):
        d = dual(states, "LEU", "ALA")
        assert d.cross_branch["angles"] == {("CB", "CA", "b:CB")}
        assert len(d.cross_branch["torsions"]) == 6
        assert len(d.cross_branch_pairs) == 13 * 4  # every Leu x Ala side-chain pair


class TestGlycine:
    @pytest.mark.parametrize("a,b", [("ASN", "GLY"), ("GLY", "ALA")])
    def test_gly_mutations_change_the_mapped_alpha_carbon(self, states, a, b):
        d = dual(states, a, b)
        cls, reasons = d.suggest_topology_class()
        assert cls == "T3"
        assert d.atoms["CA"].change is Change.A_B_PARAMETER_CHANGE
        assert not d.core_bond_changes

    def test_gly_alpha_carbon_type_has_no_bonded_consequence_in_oplsaam(self, ff, states):
        """QresFEP's Gly hybrid keeps CA as C224; for OPLS-AA/M that changes no term."""
        gly = states["GLY"]
        retyped = ChemicalState.from_q_residue(ff, "GLY")
        retyped.atoms["CA"] = replace(retyped.atoms["CA"], type="C224")
        retyped.parameterize(ff)
        d = AlchemicalTopologyDiff.compute(gly, retyped, AtomMapping.maximal_by_name(gly, retyped))
        for kind in ("bonds", "angles", "torsions", "impropers"):
            assert not d.of(kind, Change.A_B_PARAMETER_CHANGE), kind
        assert ff.atom_types["C223"] == ff.atom_types["C224"]


class TestProline:
    def test_ala_to_pro_is_a_ring_closure(self, states):
        d = dual(states, "ALA", "PRO")
        cls, reasons = d.suggest_topology_class()
        assert cls == "T4"
        ring = [b for b in d.branches if b.side == "B"]
        assert len(ring) == 1 and ring[0].anchors == {"CA", "N"}

    def test_proline_changes_backbone_parameters_too(self, states):
        d = dual(states, "ALA", "PRO")
        changed = set(d.of("atoms", Change.A_B_PARAMETER_CHANGE))
        assert {"N", "CA"} <= changed
        assert d.of("torsions", Change.A_B_PARAMETER_CHANGE)  # psi differs for Pro
        # the amide-H improper of the peptide N is replaced by Pro's CD improper
        assert [set(k) for k in d.of("impropers", Change.A_ONLY)] == [{"H", "N", "-C", "CA"}]
        assert [set(k) for k in d.of("impropers", Change.B_ONLY)] == [{"b:CD", "N", "-C", "CA"}]

    def test_hybrid_couples_the_amide_hydrogen_to_the_ring(self, states):
        d = dual(states, "ALA", "PRO")
        assert any(k[0] == "H" or k[-1] == "H" for k in d.cross_branch["torsions"])


class TestStereochemistry:
    def test_l_to_d_with_a_full_mapping_changes_no_term(self, ff):
        l_ala = ChemicalState.from_q_residue(ff, "ALA", chirality="L")
        d_ala = ChemicalState.from_q_residue(ff, "ALA", chirality="D")
        d = AlchemicalTopologyDiff.compute(l_ala, d_ala, AtomMapping.maximal_by_name(l_ala, d_ala))
        cls, reasons = d.suggest_topology_class()
        assert cls == "T2"
        assert d.unencoded_stereo == {"CA"}
        assert all(v == 0 for kind, row in d.counts().items()
                   for k, v in row.items() if k != "COMMON")


# -- consistency with the current QresFEP builder ----------------------------------------------


class _Names(dict):
    """Stand-in for QresFEP.atom_ids that returns every atom name as its own id."""

    def __contains__(self, key):
        return True

    def __getitem__(self, key):
        return key


def _qresfep_zeroed(tmp_path, a, b):
    run = QresFEP(mutation=f"{a}1{b}", chain="A", system="protein", force_field="OPLSAAM",
                  cluster="SNELLIUS", workdir=tmp_path)
    run.atom_ids = _Names()

    def hybrid(name):
        return f"b:{name.upper()}" if name.islower() else name

    from QligFEP.alchemy.state import _orient
    angles = {_orient(tuple(hybrid(n) for n in line.split()[:3])) for line in run._zero_angles()}
    torsions = {_orient(tuple(hybrid(n) for n in line.split()[:4])) for line in run._zero_torsions()}
    return angles, torsions


@pytest.mark.parametrize("a,b", [("LEU", "ALA"), ("PHE", "LEU"), ("ASN", "GLY"), ("GLY", "ALA"),
                                 ("LYS", "ALA"), ("TYR", "GLY")])
def test_qresfep_zeroes_exactly_the_cross_branch_angles(tmp_path, states, a, b):
    d = dual(states, a, b)
    angles, torsions = _qresfep_zeroed(tmp_path, a, b)
    assert angles == d.cross_branch["angles"]
    # chi1_atoms includes the CB hydrogens, so QresFEP removes every cross-branch torsion
    # (also seen in the engine by the endpoint-energy harness for LEU39ALA).
    assert torsions == d.cross_branch["torsions"]


@pytest.mark.parametrize("a,b", [(a, b) for a, b in itertools.permutations(CANONICAL, 2)
                                 if "PRO" not in (a, b)])
def test_qresfep_policy_equals_removing_every_cross_branch_term(ff, states, a, b):
    d = dual(states, a, b)
    h = HybridTopology.from_diff(d, ff, cross_branch="qresfep")
    assert h.zeroed["torsions"] == d.cross_branch["torsions"]


@pytest.mark.parametrize("a,b", [(a, b) for a, b in itertools.permutations(CANONICAL, 2)
                                 if "PRO" not in (a, b)])
def test_canonical_non_pro_pairs_keep_the_backbone_graph(states, a, b):
    d = dual(states, a, b)
    cls, _ = d.suggest_topology_class()
    assert cls == ("T3" if "GLY" in (a, b) else "T1")
    assert not d.core_bond_changes
    assert all(b.anchors == {"CA"} for b in d.branches)


@pytest.mark.parametrize("other", [r for r in CANONICAL if r != "PRO"])
def test_every_proline_mutation_is_a_ring_change(states, other):
    for a, b in ((other, "PRO"), ("PRO", other)):
        assert dual(states, a, b).suggest_topology_class()[0] == "T4"


# -- hybrid topology self-checks --------------------------------------------------------------



def hybrid(ff, states, a, b, **kw):
    return HybridTopology.from_diff(dual(states, a, b), ff, **kw)


@pytest.mark.parametrize("a,b", [(a, b) for a, b in itertools.permutations(CANONICAL, 2)
                                 if "PRO" not in (a, b)])
def test_canonical_hybrids_reproduce_both_endpoints(ff, states, a, b):
    h = hybrid(ff, states, a, b, cross_branch="qresfep", common_type="auto")
    for side in "AB":
        check = h.check_endpoint(side)
        assert check.exact, (side, check.parameter_mismatch, check.missing_terms)
        assert {j.kind for j in h.dummy_junctions(side)} == {"terminal"}


@pytest.mark.parametrize("a,b", [("GLY", "ALA"), ("ASN", "GLY")])
def test_auto_typing_rediscovers_qresfeps_non_gly_alpha_carbon(ff, states, a, b):
    h = hybrid(ff, states, a, b, common_type="auto")
    assert h.topology_type("CA") == "C224"


def test_keeping_glycines_ca_type_breaks_the_mutant_endpoint(ff, states):
    check = hybrid(ff, states, "GLY", "ALA", common_type="A").check_endpoint("B")
    assert not check.exact  # C223-C135 terms are not in OPLS-AA/M


def test_proline_needs_bonded_switching_and_has_a_dual_junction(ff, states):
    h = hybrid(ff, states, "ALA", "PRO", common_type="auto")
    a, b = h.check_endpoint("A"), h.check_endpoint("B")
    assert not (a.exact and b.exact)
    assert a.exact_with_switching and b.exact_with_switching
    assert a.n_mismatches + b.n_mismatches == 26
    ring = [j for j in h.dummy_junctions("A") if "b:CD" in j.atoms]
    assert ring and ring[0].kind == "dual" and ring[0].anchors == {"CA", "N"}


def test_zeroing_all_cross_branch_terms_reduces_dummy_coupling(ff, states):
    kept = hybrid(ff, states, "LEU", "ALA", cross_branch="none").dummy_junctions("A")[0]
    clean = hybrid(ff, states, "LEU", "ALA", cross_branch="all").dummy_junctions("A")[0]
    assert len(clean.coupling_terms["torsions"]) < len(kept.coupling_terms["torsions"])
