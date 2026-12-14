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

import numpy as np
import pytest

from QligFEP import hybrid_mapping
from QligFEP.hybrid_mapping import (
    hybrid_core_mapping,
    planar_flips_to_unmap,
    planar_torsion_flips,
    require_kartograf,
)
from QligFEP.hybrid_topology import (
    HybridTopology,
    HybridWriter,
    LibAtom,
    LigandParameters,
    adjacency,
    enumerate_angles,
    enumerate_torsions,
    read_ligand_parameters,
)
from QligFEP.provenance import BEGIN_MARKER

RES = Path(__file__).parent / "resources" / "hybrid"
# (ligand 1, ligand 2, allow core bond changes)
EDGES = [
    ("ejm_31", "ejm_42", False),  # methyl -> ethyl
    ("ejm_31", "ejm_45", False),  # methyl -> cyclopropylmethyl
    ("ejm_42", "ejm_54", False),  # C -> N element change in the core
    ("ejm_42", "ejm_46", False),  # partly mapped ring: one junction bond is dropped
    ("ejm_43", "ejm_46", True),  # isopropyl -> cyclopropyl: ring-closing bond only in ligand 2
    ("cdk8_15", "cdk8_18", False),  # dimethoxyphenyl -> indazole: phenyl maps onto the fused ring
]


@pytest.fixture(scope="module")
def hybrids():
    out = {}
    for a, b, bc in EDGES:
        lig_a, lig_b = read_ligand_parameters(a, RES), read_ligand_parameters(b, RES)
        mapping = hybrid_core_mapping(lig_a, lig_b, RES / f"{a}.sdf", RES / f"{b}.sdf", allow_bond_changes=bc)
        out[(a, b, bc)] = HybridTopology(lig_a, lig_b, mapping, allow_core_bond_changes=bc)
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
    # qprep matches the four improper types in any order
    iprm = {tuple(sorted(p[:4])): (_r(p[4]), _r(p[5])) for p in map(str.split, blocks["improper"])}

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
    # a centre listed several times (the three torsions of a SMIRNOFF improper) is one key
    # that holds every entry
    listed = {}
    for imp in impropers:
        fk, ph = iprm[tuple(sorted(types[a] for a in imp))]
        listed.setdefault(frozenset(imp), []).append((fk, 2, ph))
    for atom_set, comps_ in listed.items():
        topo[("improper", atom_set)] = _torsion_value(comps_)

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
    listed = {}
    for imp in lig.impropers:
        fk, ph = lig.improper_param(*imp)
        listed.setdefault(frozenset(to_h[x] for x in imp), []).append((fk, 2, ph))
    for atom_set, comps in listed.items():
        out[("improper", atom_set)] = _torsion_value(comps)
    return out


def _atoms_of(key):
    kind, a = key
    if kind == "angle":
        return {a[0], *a[1]}
    return set(a)


# --------------------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("edge", EDGES)
def test_mapping_invariants(hybrids, edge):
    h = hybrids[edge]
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


@pytest.mark.parametrize("edge", EDGES)
def test_end_states_reproduce_each_ligand(hybrids, edge):
    h = hybrids[edge]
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
    for dummies, own in ((dummy_a_in_s2, own_a), (dummy_b_in_s1, own_b)):
        assert not [k for k in dummies if k[0] == "torsion"], "no dummy proper torsions are kept"
        for k, v in dummies.items():
            assert own[k] == v
            group = next(g for g in h.dummy_groups if _atoms_of(k) & g.atoms)
            allowed = set(group.atoms) | {group.bond_anchor}
            anchor_angle = k[0] == "angle" and k[1][0] == group.bond_anchor and group.angle_anchor in k[1][1]
            assert _atoms_of(k) <= allowed or anchor_angle


def test_fep_atoms_and_charges(hybrids):
    h = hybrids[("ejm_31", "ejm_45", False)]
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


def test_dropped_junction_bond(hybrids):
    """A dummy ring carbon bonded to two core atoms keeps one attachment in the dummy state;
    the other is switched off."""
    h = hybrids[("ejm_42", "ejm_46", False)]
    junction = [
        t
        for t in h.terms["bond"]
        if {h.origin(x) for x in t.atoms_s1} == {"core", "B"} and (t.p1 is None) != (t.p2 is None)
    ]
    assert junction and all(t.p1 is None and t.p2 is not None for t in junction)
    assert not h.shortcut_pairs  # no shortcut through dummies once the junction is cut


def test_core_bond_change(hybrids):
    """isopropyl -> cyclopropyl: the ring-closing bond exists only in state 2, and every core
    pair that is 1-2/1-3 in one state but would interact in the other is excluded."""
    h = hybrids[("ejm_43", "ejm_46", True)]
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
    strict = hybrid_core_mapping(lig_a, lig_b, RES / "ejm_43.sdf", RES / "ejm_46.sdf")
    assert not HybridTopology(lig_a, lig_b, strict).changed_core_bonds()
    with pytest.raises(ValueError, match="bonded in only one ligand"):
        HybridTopology(lig_a, lig_b, h.mapping)


def test_core_takes_heavier_mass(hybrids):
    """A core atom that changes element keeps the larger of its two end-state masses."""
    h = hybrids[("ejm_42", "ejm_54", False)]
    w = HybridWriter(h)
    changed = [
        a
        for a in h.atoms
        if a.origin == "core" and h.lig_a.atoms[a.a_idx].element != h.lig_b.atoms[a.b_idx].element
    ]
    assert changed, "edge should contain an element change"
    for a in changed:
        ma, mb = float(w._vdw_a(a.index)[5]), float(w._vdw_b(a.index)[5])
        assert w.mass(a.index) == pytest.approx(max(ma, mb))


def test_dummy_torsions_are_switched_off(hybrids):
    h = hybrids[("ejm_31", "ejm_42", False)]
    tors = [t for t in h.terms["torsion"] if t.changes]
    assert tors and all((t.p1 is None) != (t.p2 is None) for t in tors)


def test_dummy_groups_partition_unique_atoms(hybrids):
    """Every unique atom is in exactly one dummy group, anchored on a core atom of its ligand."""
    for h in hybrids.values():
        for side in ("A", "B"):
            groups = [g for g in h.dummy_groups if g.side == side]
            grouped = [x for g in groups for x in g.atoms]
            assert sorted(grouped) == [a.index for a in h.atoms if a.origin == side]
            assert len({g.bond_anchor for g in groups}) == len(groups)
            for g in groups:
                assert h.origin(g.bond_anchor) == "core"
                assert g.angle_anchor is None or h.origin(g.angle_anchor) == "core"


def test_dummy_groups_keep_an_anchor_angle(hybrids):
    """A group with an angle anchor k keeps at least one angle i-j-k in its dummy state, so it
    is not left spinning freely about its bond anchor j."""
    for h in hybrids.values():
        for g in h.dummy_groups:
            if g.angle_anchor is None:
                continue
            kept = [
                t
                for t in h.terms["angle"]
                if (t.p2 if g.side == "A" else t.p1) is not None
                and t.atoms_s1[1] == g.bond_anchor
                and g.angle_anchor in t.atoms_s1
                and set(t.atoms_s1) & g.atoms
            ]
            assert kept, f"dummy group on atom {g.bond_anchor} has no angle to its angle anchor"


def _toy_ligand(name, names, coords, bonds):
    """A minimal LigandParameters with one atom type and uniform bonded parameters."""
    return LigandParameters(
        name=name,
        atoms=[LibAtom(n, "du", 0.0) for n in names],
        bonds=bonds,
        impropers=[],
        vdw={},
        bond_prm={("du", "du"): (600.0, 1.5)},
        angle_prm={("du", "du", "du"): (60.0, 109.5)},
        torsion_prm={("du", "du", "du", "du"): [(0.0, 1.0, 0.0, 1.0)]},
        improper_prm={},
        coords=np.asarray(coords, dtype=float),
    )


def test_unique_b_atoms_follow_their_anchor():
    """A unique-B atom keeps B's geometry relative to its core anchor, not B's absolute
    position: here the anchor is S in A and C in B, so A's position for it sits 0.26 A
    further out, and a hydrogen only in B must move with it (a bond taken from the two
    poses unchanged came out short enough to break SHAKE; see A_025 -> A_027)."""
    lig_a = _toy_ligand(
        "A",
        ["C1", "C2", "C3", "C4", "S5"],
        [[0, 0, 0], [1.5, 0, 0], [2.25, 1.3, 0], [2.25, 1.3, 1.5], [1.5, -1.77, 0]],
        [(0, 1), (1, 2), (2, 3), (1, 4)],
    )
    lig_b = _toy_ligand(
        "B",
        ["C1", "C2", "C3", "C4", "C5", "H6"],
        [[0, 0, 0], [1.5, 0, 0], [2.25, 1.3, 0], [2.25, 1.3, 1.5], [1.5, -1.51, 0], [1.5, -2.6, 0]],
        [(0, 1), (1, 2), (2, 3), (1, 4), (4, 5)],
    )
    h = HybridTopology(lig_a, lig_b, {0: 0, 1: 1, 2: 2, 3: 3, 4: 4})
    anchor, hydrogen = h.atoms[4], h.atoms[5]
    assert np.allclose(anchor.coord, lig_a.coords[4])  # core atom keeps A's position
    assert hydrogen.origin == "B"
    assert np.linalg.norm(hydrogen.coord - anchor.coord) == pytest.approx(1.09, abs=1e-9)


def test_hydrogen_bond_lengths_near_ideal(hybrids):
    """Every hybrid X-H bond starts near the b0 of a state that owns it, so SHAKE's
    constraints are satisfiable from the written coordinates."""
    for h in hybrids.values():
        for i, j in h.bonds:
            ai, aj = h.atoms[i], h.atoms[j]
            if not (ai.name.startswith("H") or aj.name.startswith("H")):
                continue
            d = float(np.linalg.norm(ai.coord - aj.coord))
            b0 = []
            if ai.a_idx is not None and aj.a_idx is not None:
                b0.append(h.lig_a.bond_param(ai.a_idx, aj.a_idx)[1])
            if ai.b_idx is not None and aj.b_idx is not None:
                b0.append(h.lig_b.bond_param(ai.b_idx, aj.b_idx)[1])
            assert min(abs(d - x) for x in b0) < 0.05, f"{ai.name}-{aj.name}: {d:.3f} A vs b0 {b0}"


def _embedded(smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol


@pytest.mark.parametrize("smiles", ["CC(N)=O", "NC(N)=O", "COC(N)=O"])  # amide, urea, carbamate
def test_planar_flip_swapped_amide_hydrogens(smiles):
    """Swapping the two N-H hydrogens of an -NH2 on a carbonyl maps a cis torsion onto a trans one."""
    mol = _embedded(smiles)
    nitrogen = next(a for a in mol.GetAtoms() if a.GetSymbol() == "N")
    h1, h2 = (n.GetIdx() for n in nitrogen.GetNeighbors() if n.GetSymbol() == "H")
    identity = {a.GetIdx(): a.GetIdx() for a in mol.GetAtoms()}
    assert planar_torsion_flips(mol, mol, identity) == []
    assert planar_flips_to_unmap(mol, mol, identity) == []
    swapped = {**identity, h1: h2, h2: h1}
    flips = planar_torsion_flips(mol, mol, swapped)
    assert flips and all({h1, h2} & {i, m} for i, _, _, m in flips)
    # the hydrogens go, not the heavier groups on the carbonyl carbon
    assert planar_flips_to_unmap(mol, mol, swapped) == sorted((h1, h2))
    trimmed = {a: b for a, b in swapped.items() if a not in (h1, h2)}
    assert planar_torsion_flips(mol, mol, trimmed) == []


def test_planar_flip_z_to_e_alkene():
    """(Z)- -> (E)-1-chloropropene mapped atom by atom: Cl and H of the CHCl end are unmapped,
    which costs fewer atoms than the methyl and H of the other end."""
    z, e = _embedded("Cl/C=C\\C"), _embedded("Cl/C=C/C")
    mapping = {a.GetIdx(): a.GetIdx() for a in z.GetAtoms()}
    assert planar_torsion_flips(z, e, mapping)
    drop = planar_flips_to_unmap(z, e, mapping)
    assert sorted(z.GetAtomWithIdx(x).GetSymbol() for x in drop) == ["Cl", "H"]
    assert {z.GetAtomWithIdx(x).GetNeighbors()[0].GetIdx() for x in drop} == {1}
    for x in drop:
        del mapping[x]
    assert planar_torsion_flips(z, e, mapping) == []


def test_planar_flip_ignores_rotatable_and_linear_bonds():
    butane_a, butane_b = _embedded("CCCC"), _embedded("CCCC")
    from rdkit.Chem import rdMolTransforms as T

    T.SetDihedralDeg(butane_a.GetConformer(), 0, 1, 2, 3, 60.0)
    T.SetDihedralDeg(butane_b.GetConformer(), 0, 1, 2, 3, 180.0)
    identity = {a.GetIdx(): a.GetIdx() for a in butane_a.GetAtoms()}
    assert planar_torsion_flips(butane_a, butane_b, identity) == []
    allene = _embedded("C=C=C")
    assert planar_torsion_flips(allene, allene, {a.GetIdx(): a.GetIdx() for a in allene.GetAtoms()}) == []


def test_core_mapping_unmaps_flipped_amide(tmp_path):
    """ejm_31 mapped atom by atom onto a copy whose acetamide is rotated to the other rotamer:
    the acetyl oxygen and methyl leave the core; the N-H and the rest of the ligand stay."""
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms

    lig = read_ligand_parameters("ejm_31", RES)
    mol = Chem.MolFromMolFile(str(RES / "ejm_31.sdf"), removeHs=False)
    methyl, carbonyl, _, nitrogen, aryl = mol.GetSubstructMatch(Chem.MolFromSmarts("[CH3]C(=O)[NH]c"))
    conf = mol.GetConformer()
    turned = rdMolTransforms.GetDihedralDeg(conf, methyl, carbonyl, nitrogen, aryl) + 180.0
    rdMolTransforms.SetDihedralDeg(conf, aryl, nitrogen, carbonyl, methyl, turned)
    Chem.MolToMolFile(mol, str(tmp_path / "rotamer.sdf"))

    identity = {i: i for i in range(lig.n_atoms)}
    same = hybrid_core_mapping(lig, lig, RES / "ejm_31.sdf", RES / "ejm_31.sdf", mapping=identity)
    assert same == identity
    mapping = hybrid_core_mapping(lig, lig, RES / "ejm_31.sdf", tmp_path / "rotamer.sdf", mapping=identity)
    acetyl = {
        methyl,
        *(n.GetIdx() for n in mol.GetAtomWithIdx(carbonyl).GetNeighbors() if n.GetSymbol() == "O"),
    }
    acetyl |= {n.GetIdx() for n in mol.GetAtomWithIdx(methyl).GetNeighbors() if n.GetSymbol() == "H"}
    assert set(identity) - set(mapping) == acetyl


def test_ligand_files_with_provenance_header(tmp_path):
    """Ligand .lib/.prm files written by QligFEP start with a ``*`` comment block."""
    for ext in ("lib", "prm", "pdb"):
        text = (RES / f"ejm_31.{ext}").read_text()
        header = "" if ext == "pdb" else f"{BEGIN_MARKER}\n* Generated : by a test\n"
        (tmp_path / f"ejm_31.{ext}").write_text(header + text)
    stamped, plain = read_ligand_parameters("ejm_31", tmp_path), read_ligand_parameters("ejm_31", RES)
    for attr in (
        "atoms",
        "bonds",
        "impropers",
        "vdw",
        "bond_prm",
        "angle_prm",
        "torsion_prm",
        "improper_prm",
    ):
        assert getattr(stamped, attr) == getattr(plain, attr)


@pytest.mark.parametrize("edge", EDGES)
def test_test_edges_have_no_planar_flips(hybrids, edge):
    from QligFEP.hybrid_mapping import load_sdf

    a, b, _ = edge
    mol_a, mol_b = load_sdf(RES / f"{a}.sdf"), load_sdf(RES / f"{b}.sdf")
    assert planar_torsion_flips(mol_a, mol_b, hybrids[edge].mapping) == []


@pytest.mark.slow
@pytest.mark.integration
def test_qligfep_cli_hybrid_water_leg(tmp_path):
    """Full qligfep setup of a water leg (runs qprep)."""
    lig1, lig2 = "ejm_31", "ejm_42"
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
        minimize=False,
        production=False,
        hybrid_topology=True,
        hybrid_max_distance=None,
        hybrid_bond_changes=False,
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
    assert (record["lig1"], record["lig2"]) == (lig1, lig2)
    assert record["dummy_groups"]
    for generated in (inp / f"{lig1}_{lig2}_hybrid.lib", inp / f"AMBER14sb_{lig1}_{lig2}_merged.prm"):
        assert generated.read_text().startswith(BEGIN_MARKER)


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
