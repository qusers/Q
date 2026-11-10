"""Tests for the hybrid (single-residue) topology builder.

The central check (``test_end_states_reproduce_each_ligand``) does not trust the builder's
internal term tables: it re-reads the *written* ``.lib``, ``.prm`` blocks and FEP sections,
emulates how qprep/qdyn combine them (topology terms, removal of redefined terms, per-state
FEP codes) and verifies that, in each end state, the bonded terms acting on that ligand's
real atoms are exactly the ligand's own terms.
"""

import itertools
import json
import shutil
from pathlib import Path

import pytest

from QligFEP import hybrid_mapping
from QligFEP.hybrid_mapping import hybrid_core_mapping, require_kartograf
from QligFEP.hybrid_topology import (
    HybridTopology,
    HybridWriter,
    adjacency,
    enumerate_angles,
    enumerate_torsions,
    read_ligand_parameters,
)

RES = Path(__file__).parent / "resources" / "hybrid"
# (ligand 1, ligand 2, allow core bond changes, core method)
EDGES = [
    ("ejm_31", "ejm_42", False, "kartograf"),  # methyl -> ethyl
    ("ejm_31", "ejm_45", False, "kartograf"),  # methyl -> cyclopropylmethyl
    ("ejm_42", "ejm_54", False, "kartograf"),  # C -> N element change in the core
    ("ejm_42", "ejm_46", False, "kartograf"),  # partly mapped ring: tmd drops a junction bond
    ("ejm_43", "ejm_46", True, "kartograf"),  # isopropyl -> cyclopropyl: ring-closing bond only in ligand 2
    (
        "cdk8_15",
        "cdk8_18",
        False,
        "kartograf",
    ),  # dimethoxyphenyl -> indazole: phenyl maps onto the fused ring
    ("cdk8_15", "cdk8_18", False, "heavyatom_p"),  # same edge, ring systems kept whole
]
MODES = ["openfe", "tmd"]


@pytest.fixture(scope="module")
def hybrids():
    out = {}
    for a, b, bc, core in EDGES:
        lig_a, lig_b = read_ligand_parameters(a, RES), read_ligand_parameters(b, RES)
        for mode in MODES:
            mapping = hybrid_core_mapping(
                lig_a,
                lig_b,
                RES / f"{a}.sdf",
                RES / f"{b}.sdf",
                mode,
                allow_bond_changes=bc,
                core_method=core,
            )
            out[(a, b, bc, core, mode)] = HybridTopology(
                lig_a, lig_b, mapping, mode=mode, allow_core_bond_changes=bc
            )
    return out


def _r(x):
    return round(float(x), 3)


# --------------------------------------------------------------------------------------
# A small emulation of qprep + qdyn's handling of the written files
# --------------------------------------------------------------------------------------


def _sections(text):
    sec, cur = {}, None
    for line in text.splitlines():
        line = line.split("!")[0].strip()
        if not line:
            continue
        if line.startswith("["):
            cur = line.strip("[]").lower()
            sec.setdefault(cur, [])
        elif cur:
            sec[cur].append(line.split())
    return sec


def _torsion_value(components):
    comps = tuple(
        sorted((_r(fk), _r(abs(float(m))), _r(ph)) for fk, m, ph in components if abs(float(fk)) > 1e-6)
    )
    return comps or None


def effective_terms(writer: HybridWriter):
    """Per-state {term key: params} as Q would evaluate them (bonds, angles, torsions, impropers)."""
    lib = _sections(writer.lib_text())
    names = [row[1] for row in lib["atoms"]]
    types = [row[2] for row in lib["atoms"]]
    idx = {n: i for i, n in enumerate(names)}
    bonds = [(idx[x], idx[y]) for x, y in lib["bonds"]]
    impropers = [tuple(idx[n] for n in row) for row in lib.get("impropers", [])]
    blocks = writer.prm_blocks()
    bprm = {tuple(p[:2]): (_r(p[2]), _r(p[3])) for p in map(str.split, blocks["bonds"])}
    aprm = {tuple(p[:3]): tuple(_r(v) for v in p[3:]) for p in map(str.split, blocks["angle"])}
    tprm = {}
    for p in map(str.split, blocks["torsion"]):
        tprm.setdefault(tuple(p[:4]), []).append((p[4], p[5], p[6]))
    iprm = {tuple(p[:4]): (_r(p[4]), _r(p[5])) for p in map(str.split, blocks["improper"])}

    def look(table, atoms):
        t = tuple(types[a] for a in atoms)
        return table.get(t, table.get(tuple(reversed(t))))

    adj = adjacency(len(names), bonds)
    topo = {}
    for b in bonds:
        topo[("bond", frozenset(b))] = look(bprm, b)
    for a in enumerate_angles(adj):
        topo[("angle", (a[1], frozenset((a[0], a[2]))))] = look(aprm, a)
    for t in enumerate_torsions(adj):
        topo[("torsion", min(t, t[::-1]))] = _torsion_value(look(tprm, t))
    for imp in impropers:
        fk, ph = iprm[tuple(types[a] for a in imp)]
        topo[("improper", frozenset(imp))] = _torsion_value([(fk, 2, ph)])

    fep = _sections(writer.fep_bonded_sections(topo_offset=0))
    states = [dict(topo), dict(topo)]
    btypes = {int(r[0]): (_r(r[1]), _r(r[2])) for r in fep.get("bond_types", [])}
    for i, j, c1, c2 in fep.get("change_bonds", []):
        key = ("bond", frozenset((int(i) - 1, int(j) - 1)))
        for s, c in enumerate((c1, c2)):
            states[s][key] = btypes[int(c)] if int(c) else None
    atypes = {int(r[0]): tuple(_r(v) for v in r[1:]) for r in fep.get("angle_types", [])}
    for i, j, k, c1, c2 in fep.get("change_angles", []):
        key = ("angle", (int(j) - 1, frozenset((int(i) - 1, int(k) - 1))))
        for s, c in enumerate((c1, c2)):
            states[s][key] = atypes[int(c)] if int(c) else None
    ttypes = {int(r[0]): (r[1], r[2], r[3]) for r in fep.get("torsion_types", [])}
    comps = [{}, {}]
    for *quad, c1, c2 in fep.get("change_torsions", []):
        atoms = tuple(int(x) - 1 for x in quad)
        is_proper = all(atoms[n + 1] in adj[atoms[n]] for n in range(3))
        key = ("torsion", min(atoms, atoms[::-1])) if is_proper else ("improper", frozenset(atoms))
        for s, c in enumerate((c1, c2)):
            comps[s].setdefault(key, [])
            if int(c):
                comps[s][key].append(ttypes[int(c)])
    for s in range(2):
        for key, cs in comps[s].items():
            if key[0] == "torsion":
                states[s][key] = None  # Q removes the topology torsion with the same atoms
            states[s][key] = _torsion_value(cs) if cs else None
    # drop absent and zero-force placeholder terms
    clean = []
    for st in states:
        clean.append(
            {k: v for k, v in st.items() if v is not None and not (k[0] in ("bond", "angle") and v[0] == 0)}
        )
    return clean


def own_terms(lig, to_h):
    """A ligand's own bonded terms in hybrid indices, normalized like ``effective_terms``."""
    adj = adjacency(lig.n_atoms, lig.bonds)
    out = {}
    for i, j in lig.bonds:
        out[("bond", frozenset((to_h[i], to_h[j])))] = tuple(_r(v) for v in lig.bond_param(i, j))
    for i, j, k in enumerate_angles(adj):
        out[("angle", (to_h[j], frozenset((to_h[i], to_h[k]))))] = tuple(
            _r(v) for v in lig.angle_param(i, j, k)
        )
    for t in enumerate_torsions(adj):
        h = tuple(to_h[x] for x in t)
        comps = [(fk / paths, m, ph) for fk, m, ph, paths in lig.torsion_param(*t)]
        val = _torsion_value(comps)
        if val:
            out[("torsion", min(h, h[::-1]))] = val
    for imp in lig.impropers:
        fk, ph = lig.improper_param(*imp)
        out[("improper", frozenset(to_h[x] for x in imp))] = _torsion_value([(fk, 2, ph)])
    return out


def _atoms_of(key):
    kind, a = key
    if kind == "angle":
        return {a[0], *a[1]}
    return set(a)


# --------------------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("edge", EDGES)
def test_mapping_invariants(hybrids, edge, mode):
    h = hybrids[(*edge, mode)]
    la, lb = h.lig_a, h.lig_b
    bonds_a = {frozenset(b) for b in la.bonds}
    bonds_b = {frozenset(b) for b in lb.bonds}
    for i, j in h.mapping.items():
        assert (la.atoms[i].element == "H") == (lb.atoms[j].element == "H")
    for i1, i2 in itertools.combinations(h.mapping, 2):
        if h.allow_core_bond_changes and "H" not in (la.atoms[i1].element, la.atoms[i2].element):
            continue
        assert (frozenset((i1, i2)) in bonds_a) == (frozenset((h.mapping[i1], h.mapping[i2])) in bonds_b)
    # X-H bonds of mapped hydrogens keep their length (Q SHAKE lengths are fixed per run)
    for t in h.terms["bond"]:
        names = [h.atoms[x].name for x in t.atoms_s1]
        if any(n.startswith("H") for n in names) and t.p1 is not None and t.p2 is not None:
            assert t.p1[1] == pytest.approx(t.p2[1], abs=1e-3)
    assert h.n_atoms == la.n_atoms + lb.n_atoms - len(h.mapping)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("edge", EDGES)
def test_end_states_reproduce_each_ligand(hybrids, edge, mode):
    h = hybrids[(*edge, mode)]
    writer = HybridWriter(h)
    s1, s2 = effective_terms(writer)
    real_a = {a.index for a in h.atoms if a.origin in ("core", "A")}
    real_b = {a.index for a in h.atoms if a.origin in ("core", "B")}
    uniq_a = real_a - real_b
    uniq_b = real_b - real_a

    for state, real, lig, to_h in ((s1, real_a, h.lig_a, h.a2h), (s2, real_b, h.lig_b, h.b2h)):
        restricted = {k: v for k, v in state.items() if _atoms_of(k) <= real}
        assert restricted == own_terms(lig, to_h)

    for state in (s1, s2):
        for key in state:
            atoms = _atoms_of(key)
            assert not (atoms & uniq_a and atoms & uniq_b), f"term {key} couples unique A and unique B atoms"

    # Dummy terms in the state where those atoms are dummies
    own_a, own_b = own_terms(h.lig_a, h.a2h), own_terms(h.lig_b, h.b2h)
    dummy_a_in_s2 = {k: v for k, v in s2.items() if _atoms_of(k) & uniq_a}
    dummy_b_in_s1 = {k: v for k, v in s1.items() if _atoms_of(k) & uniq_b}
    if mode == "openfe":
        assert dummy_a_in_s2 == {k: v for k, v in own_a.items() if _atoms_of(k) & uniq_a}
        assert dummy_b_in_s1 == {k: v for k, v in own_b.items() if _atoms_of(k) & uniq_b}
    else:
        for dummies, own in ((dummy_a_in_s2, own_a), (dummy_b_in_s1, own_b)):
            assert not [k for k in dummies if k[0] == "torsion"], "tmd keeps no dummy proper torsions"
            for k, v in dummies.items():
                assert own[k] == v
                group = next(g for g in h.dummy_groups if _atoms_of(k) & g.atoms)
                allowed = set(group.atoms) | {group.bond_anchor}
                anchor_angle = (
                    k[0] == "angle" and k[1][0] == group.bond_anchor and group.angle_anchor in k[1][1]
                )
                assert _atoms_of(k) <= allowed or anchor_angle


@pytest.mark.parametrize("mode", MODES)
def test_fep_atoms_and_charges(hybrids, mode):
    h = hybrids[("ejm_31", "ejm_45", False, "kartograf", mode)]
    w = HybridWriter(h)
    q1 = sum(w.charges(a.index)[0] for a in h.atoms)
    q2 = sum(w.charges(a.index)[1] for a in h.atoms)
    assert q1 == pytest.approx(h.lig_a.charge)
    assert q2 == pytest.approx(h.lig_b.charge)
    for atom in h.atoms:
        t1, t2 = w.state_types(atom.index)
        assert (t1 == "DUM") == (atom.origin == "B")
        assert (t2 == "DUM") == (atom.origin == "A")
    defined = {line.split()[0] for line in w.fep_vdw_lines()} | {"DUM"}
    used = {t for a in h.atoms for t in w.state_types(a.index)}
    assert used <= defined
    assert len(w.excluded_pairs()) == sum(a.origin == "A" for a in h.atoms) * sum(
        a.origin == "B" for a in h.atoms
    )


@pytest.mark.parametrize("mode", MODES)
def test_dropped_junction_bond(hybrids, mode):
    """A dummy ring carbon bonded to two core atoms: tmd keeps one attachment in the dummy
    state and switches the other off; openfe keeps both."""
    h = hybrids[("ejm_42", "ejm_46", False, "kartograf", mode)]
    junction = [
        t
        for t in h.terms["bond"]
        if {h.origin(x) for x in t.atoms_s1} == {"core", "B"} and (t.p1 is None) != (t.p2 is None)
    ]
    if mode == "tmd":
        assert junction and all(t.p1 is None and t.p2 is not None for t in junction)
        assert not h.shortcut_pairs  # no shortcut through dummies once the junction is cut
    else:
        assert not junction


@pytest.mark.parametrize("mode", MODES)
def test_core_bond_change(hybrids, mode):
    """isopropyl -> cyclopropyl: the ring-closing bond exists only in state 2, and every core
    pair that is 1-2/1-3 in one state but would interact in the other is excluded."""
    h = hybrids[("ejm_43", "ejm_46", True, "kartograf", mode)]
    changed = h.changed_core_bonds()
    assert len(changed) == 1
    assert changed[0].p1 is None and changed[0].p2 is not None
    excluded = {frozenset(p) for p in HybridWriter(h).excluded_pairs()}
    phys_a, phys_b, _, _ = h.state_distances()
    core = [a.index for a in h.atoms if a.origin == "core"]
    for i, j in itertools.combinations(core, 2):
        da, db = phys_a.get(frozenset((i, j)), 99), phys_b.get(frozenset((i, j)), 99)
        if min(da, db) <= 2 and max(da, db) >= 3:
            assert frozenset((i, j)) in excluded
    # without the option the same pair keeps a smaller core with no changed core bond
    lig_a, lig_b = h.lig_a, h.lig_b
    strict = hybrid_core_mapping(lig_a, lig_b, RES / "ejm_43.sdf", RES / "ejm_46.sdf", mode)
    assert not HybridTopology(lig_a, lig_b, strict, mode=mode).changed_core_bonds()
    with pytest.raises(ValueError, match="bonded in only one ligand"):
        HybridTopology(lig_a, lig_b, h.mapping, mode=mode)


def _split_ring_systems(lig, sdf, mapped):
    """Ring systems (fused rings merged) of ``lig`` that are only partly in the core."""
    from rdkit import Chem

    from QligFEP.restraints.atom_mapping import AtomMapperHelper

    mol = Chem.RemoveHs(Chem.MolFromMolFile(str(sdf), removeHs=False))
    systems = AtomMapperHelper().identify_and_enumerate_rings(mol).values()
    return [sorted(lig.atoms[i].name for i in s) for s in systems if 0 < len(s & mapped) < len(s)]


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("edge", sorted({(a, b) for a, b, _, _ in EDGES}))
def test_restraint_core_matches_dual_topology_restraints(edge, mode):
    """The heavy atoms of a ``heavyatom_p`` hybrid core are the atoms the dual topology restrains."""
    from QligFEP.CLI.utils import parse_restraint_method
    from QligFEP.restraints.restraint_setter import RestraintSetter

    a, b = edge
    lig_a, lig_b = read_ligand_parameters(a, RES), read_ligand_parameters(b, RES)
    params = parse_restraint_method("heavyatom_p")
    params.pop("kartograf_max_atom_distance")
    restrained = RestraintSetter(RES / f"{a}.sdf", RES / f"{b}.sdf").set_restraints(**params)
    mapping = hybrid_core_mapping(
        lig_a, lig_b, RES / f"{a}.sdf", RES / f"{b}.sdf", mode, core_method="heavyatom_p"
    )
    heavy = {i: j for i, j in mapping.items() if lig_a.atoms[i].element != "H"}
    assert heavy == {int(i): int(j) for i, j in restrained.items()}


@pytest.mark.parametrize("mode", MODES)
def test_restraint_core_keeps_ring_systems_whole(hybrids, mode):
    """With ``heavyatom_p`` the phenyl of cdk8_15 is not mapped onto half of cdk8_18's indazole:
    each ring system is either fully shared or fully unique to its own ligand."""
    a, b = "cdk8_15", "cdk8_18"
    loose = hybrids[(a, b, False, "kartograf", mode)]
    strict = hybrids[(a, b, False, "heavyatom_p", mode)]
    assert _split_ring_systems(loose.lig_b, RES / f"{b}.sdf", set(loose.mapping.values()))
    assert not _split_ring_systems(strict.lig_a, RES / f"{a}.sdf", set(strict.mapping))
    assert not _split_ring_systems(strict.lig_b, RES / f"{b}.sdf", set(strict.mapping.values()))
    assert set(strict.mapping.items()) < set(loose.mapping.items())
    # the dimethoxyphenyl and the methylindazole both hang off the shared CH2 linker
    unique_a = {x.name for x in strict.atoms if x.origin == "A" and x.name[0] != "H"}
    assert {"C15", "C16", "C17", "C18", "C19", "C20"} <= unique_a


def test_core_masses_follow_mode(hybrids):
    """openfe uses the mean endpoint mass, tmd the larger one (element-changing edge)."""
    for mode, combine in (("openfe", lambda a, b: 0.5 * (a + b)), ("tmd", max)):
        h = hybrids[("ejm_42", "ejm_54", False, "kartograf", mode)]
        w = HybridWriter(h)
        changed = [
            a
            for a in h.atoms
            if a.origin == "core" and h.lig_a.atoms[a.a_idx].element != h.lig_b.atoms[a.b_idx].element
        ]
        assert changed, "edge should contain an element change"
        for a in changed:
            ma, mb = float(w._vdw_a(a.index)[5]), float(w._vdw_b(a.index)[5])
            assert w.mass(a.index) == pytest.approx(combine(ma, mb))


def test_tmd_drops_dummy_torsions_openfe_keeps_them(hybrids):
    h_ofe = hybrids[("ejm_31", "ejm_42", False, "kartograf", "openfe")]
    h_tmd = hybrids[("ejm_31", "ejm_42", False, "kartograf", "tmd")]
    assert not any(t.changes for terms in h_ofe.terms.values() for t in terms)
    tors = [t for t in h_tmd.terms["torsion"] if t.changes]
    assert tors and all((t.p1 is None) != (t.p2 is None) for t in tors)


@pytest.mark.slow
@pytest.mark.integration
@pytest.mark.parametrize(
    "mode, lig1, lig2, core",
    [
        ("openfe", "ejm_31", "ejm_42", "kartograf"),
        ("tmd", "ejm_31", "ejm_42", "kartograf"),
        ("openfe", "cdk8_15", "cdk8_18", "heavyatom_p"),
    ],
)
def test_qligfep_cli_hybrid_water_leg(tmp_path, mode, lig1, lig2, core):
    """Full qligfep setup of a water leg (runs qprep)."""
    from QligFEP.CLI.parser_base import parse_arguments  # noqa: F401  (import check)
    from QligFEP.CLI.qligfep_cli import main
    from QligFEP.settings.settings import BIN

    if not (BIN / "qprep").exists():
        pytest.skip("qprep binary not available")
    for lig in (lig1, lig2):
        for ext in ("lib", "prm", "pdb", "sdf"):
            shutil.copy(RES / f"{lig}.{ext}", tmp_path)
    water = Path(__file__).parents[2] / "tutorials" / "Tyk2" / "setupFEP" / "water.pdb"
    shutil.copy(water, tmp_path / "water.pdb")

    import argparse
    import os

    args = argparse.Namespace(
        lig1=lig1,
        lig2=lig2,
        FF="AMBER14sb",
        system="water",
        cluster="LOCAL",
        sphereradius="25",
        cysbond="none",
        start="0.5",
        temperature="298",
        replicates="2",
        sampling="sigmoidal",
        timestep="2fs",
        to_clean=None,
        water_thresh=1.4,
        dr_force=0.5,
        random_state=42,
        wath_ligand_only=False,
        neq=False,
        neq_reps=5,
        neq_steps=50000,
        neq_eq_steps=1000,
        neq_relax_steps=5000,
        neq_L=8.0,
        neq_schedule="sigmoidal",
        softcore_method="standard",
        charge_method="ion_match",
        protein_charge=None,
        restraint_method="heavyatom_p",
        windows=10,
        log="error",
        hybrid_topology=mode,
        hybrid_max_distance=None,
        hybrid_bond_changes=False,
        hybrid_core=core,
    )
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(args)
    finally:
        os.chdir(cwd)
    inp = tmp_path / f"FEP_{lig1}_{lig2}" / "inputfiles"
    fep = (inp / "FEP1.fep").read_text()
    assert "LID" not in (inp / f"{lig1}_{lig2}.pdb").read_text()
    assert "[excluded_pairs]" in fep
    assert "qprep ended normally" in (inp / "qprep.out").read_text() or (inp / "dualtop.top").exists()
    md = (inp / "md_0500_0500.inp").read_text()
    assert "[distance_restraints]\n\n" in md or "[distance_restraints]" not in md
    record = json.loads((inp / "hybrid_mapping.json").read_text())
    assert record["mode"] == mode
    assert record["core"] == core


@pytest.mark.parametrize(
    "installed, ok", [("1.0.1", False), ("1.1.0", False), ("1.2.0", True), ("2.0.0", True)]
)
def test_require_kartograf(monkeypatch, installed, ok):
    """Old Kartograf releases lack the mapper options the hybrid core needs; say so up front."""
    monkeypatch.setattr(hybrid_mapping, "version", lambda _: installed)
    if ok:
        require_kartograf()
    else:
        with pytest.raises(RuntimeError, match=r"kartograf>=1\.2\.0.*" + installed):
            require_kartograf()
