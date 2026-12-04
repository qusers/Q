"""Tests for the noncanonical-residue endpoint parameterisation (QligFEP.ncaa_params).

Needs the OpenFF stack (openff-toolkit, openff-nagl); skipped otherwise. The qprep
checks additionally need the compiled qprep binary.
"""

from __future__ import annotations

import json
import math
from decimal import Decimal
from pathlib import Path

import pytest

pytest.importorskip("openff.toolkit")
pytest.importorskip("openff.nagl")

from QligFEP import ncaa_params as nc  # noqa: E402

QPREP = Path(nc.__file__).resolve().parents[1] / "q6" / "bin" / "q6" / "qprep"
HOST = nc.FF_DIR / "OPLSAAM"
EXPECTED_SIDE_CHAINS = {
    "NLE": ["CB", "HB2", "HB3", "CG", "HG2", "HG3", "CD", "HD2", "HD3", "CE", "HE1", "HE2", "HE3"],
    "ABA": ["CB", "HB2", "HB3", "CG", "HG1", "HG2", "HG3"],
    "PFF": ["CB", "HB2", "HB3", "CG", "CD1", "HD1", "CD2", "HD2", "CE1", "HE1", "CE2", "HE2", "CZ", "F"],
    "DAL": ["CB", "HB1", "HB2", "HB3"],
}
MODES = list(nc.BACKBONE_MODES)


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """Every test residue in both backbone modes, written to disk."""
    out = tmp_path_factory.mktemp("ncaa")
    result = {}
    for code, (desc, smi, rename) in nc.TEST_RESIDUES.items():
        for mode in MODES:
            res = nc.build_residue(code, smi, description=desc, backbone=mode, rename=rename)
            result[(code, mode)] = (res, res.write(out / mode))
    return result


@pytest.fixture(scope="module")
def host_lib():
    return nc.read_lib(HOST.with_suffix(".lib"))


CASES = [(code, mode) for code in nc.TEST_RESIDUES for mode in MODES]


@pytest.mark.parametrize("code,mode", CASES)
def test_net_charge_is_integral(built, code, mode):
    res, paths = built[(code, mode)]
    # exact decimal arithmetic on what the library file actually says
    lib = nc.read_lib(paths["lib"])[code]
    total = sum(Decimal(f"{q:.4f}") for *_, q in lib.atoms)
    assert total == Decimal(res.net_charge) == 0
    groups = sum(Decimal(f"{a['charge']:.4f}") for a in res.atoms)
    assert groups == total


@pytest.mark.parametrize("code,mode", CASES)
def test_atom_naming_and_connections(built, code, mode):
    res, paths = built[(code, mode)]
    lib = nc.read_lib(paths["lib"])[code]
    names = [n for n, _, _ in lib.atoms]
    assert names[:4] == ["N", "H", "CA", "HA"] and names[-2:] == ["C", "O"]
    assert names[4:-2] == EXPECTED_SIDE_CHAINS[code]
    assert len(set(names)) == len(names) and all(len(n) <= 4 for n in names)
    assert lib.connections == {"head": "N", "tail": "C"}
    bonded = {frozenset(b) for b in lib.bonds}
    for pair in (("N", "H"), ("N", "CA"), ("CA", "HA"), ("CA", "C"), ("C", "O"), ("CA", "CB")):
        assert frozenset(pair) in bonded
    assert all(len(t) <= nc.Q_KEYLENGTH for _, t, _ in lib.atoms)


@pytest.mark.parametrize("code", nc.TEST_RESIDUES)
def test_opls_mode_backbone_is_host_backbone(built, host_lib, code):
    """In 'opls' mode N/H/CA/HA/C/O are identical (type and charge) to OPLS ALA: they stay COMMON."""
    res, _ = built[(code, "opls")]
    ala = {n: (t, q) for n, t, q in host_lib["ALA"].atoms}
    for atom in res.atoms:
        if atom["name"] in nc.BACKBONE_NAMES:
            assert (atom["type"], atom["charge"]) == ala[atom["name"]]
        else:
            assert atom["type"].startswith(code)


@pytest.mark.parametrize("code", nc.TEST_RESIDUES)
def test_openff_mode_backbone_differs_from_host(built, host_lib, code):
    """In 'openff' mode the backbone is OpenFF-typed: it can NOT be common with an OPLS residue."""
    res, _ = built[(code, "openff")]
    ala = {n: q for n, _, q in host_lib["ALA"].atoms}
    bb = {a["name"]: a for a in res.atoms if a["name"] in nc.BACKBONE_NAMES}
    assert all(a["type"].startswith(code) for a in bb.values())
    assert max(abs(bb[n]["charge"] - ala[n]) for n in bb) > 0.05


@pytest.mark.parametrize("code,mode", CASES)
def test_lib_parses_with_qligfep_reader(built, code, mode):
    io = pytest.importorskip("QligFEP.IO")
    res, paths = built[(code, mode)]
    parsed = io.parse_lib(str(paths["lib"].with_suffix("")))
    assert list(parsed) == [code]
    atoms = parsed[code]["atoms"]
    assert [a["name"] for a in atoms] == [a["name"] for a in res.atoms]
    assert [a["type"] for a in atoms] == [a["type"] for a in res.atoms]
    assert math.isclose(sum(a["charge"] for a in atoms), res.net_charge, abs_tol=1e-9)
    grouped = [n for g in parsed[code]["charge_groups"] for n in g]
    assert sorted(grouped) == sorted(a["name"] for a in res.atoms)


def _peptide_terms(lib_x, host_lib, prev, nxt):
    """Bond/angle/torsion type tuples of prev-X-next built from library bonds/connections."""
    edges = []
    types = {}
    for tag, lib in (("p", host_lib[prev]), ("x", lib_x), ("n", host_lib[nxt])):
        for name, tac, _ in lib.atoms:
            types[(tag, name)] = tac
        edges += [((tag, a), (tag, b)) for a, b in lib.bonds]
    edges += [(("p", host_lib[prev].connections["tail"]), ("x", "N")), (("x", "C"), ("n", host_lib[nxt].connections["head"]))]
    terms = nc._graph_terms(edges)
    return {kind: [tuple(types[a] for a in t) for t in items] for kind, items in terms.items()}


@pytest.mark.parametrize("code,mode", CASES)
@pytest.mark.parametrize("prev,nxt", [("ALA", "PRO"), ("GLY", "GLY"), ("PRO", "SER"), ("ACE", "NMA")])
def test_prm_covers_every_bonded_type(built, host_lib, code, mode, prev, nxt):
    """Merged host + fragment parameters resolve every term of prev-X-next, using Q's lookup rules."""
    res, paths = built[(code, mode)]
    tables = nc.read_prm(HOST.with_suffix(".prm")).merge(nc.read_prm(paths["prm"]))
    lib_x = nc.read_lib(paths["lib"])[code]
    terms = _peptide_terms(lib_x, host_lib, prev, nxt)
    missing = [("bond", t) for t in terms["bond"] if tables.bond(*t) is None]
    missing += [("angle", t) for t in terms["angle"] if tables.angle(*t) is None]
    missing += [("torsion", t) for t in terms["torsion"] if tables.torsion(*t) is None]
    for t in lib_x.impropers:
        if not any(a[0] in "+-" for a in t):
            if tables.improper(*(lib_x.types[a] for a in t)) is None:
                missing.append(("improper", t))
    assert not missing, missing[:10]
    for _, t, _ in lib_x.atoms:
        assert t in tables.atom_types


@pytest.mark.parametrize("code", nc.TEST_RESIDUES)
def test_fragment_torsions_are_not_duplicated(built, code):
    """Q sums every exact-match torsion line, so a type tuple may appear only once per term set."""
    for mode in MODES:
        res, paths = built[(code, mode)]
        frag = nc.read_prm(paths["prm"])
        host = nc.read_prm(HOST.with_suffix(".prm"))
        for key, lines in frag.torsions.items():
            assert key not in host.torsions and key[::-1] not in host.torsions
            n = [round(abs(line[1])) for line in lines]
            assert len(n) == len(set(n)), (key, lines)


def test_d_and_l_alanine_share_parameters():
    """Stereo is not encoded: D- and L-Ala give the same lib/prm (NAGL charges are graph-based)."""
    dal = nc.build_residue("DAL", nc.TEST_RESIDUES["DAL"][1])
    lal = nc.build_residue("LAL", "C[C@H](N)C(=O)O")
    assert dal.provenance["ca_handedness"] == "D" and lal.provenance["ca_handedness"] == "L"
    strip = lambda text, code: [ln.replace(code, "XXX") for ln in text.splitlines() if not ln.startswith("*")]  # noqa: E731
    assert strip(dal.prm_text(), "DAL") == strip(lal.prm_text(), "LAL")
    assert strip(dal.lib_text(), "DAL")[1:] == strip(lal.lib_text(), "LAL")[1:]  # header line names the residue


@pytest.mark.parametrize("code,mode", CASES)
def test_provenance_record(built, code, mode):
    res, paths = built[(code, mode)]
    prov = json.loads(paths["provenance"].read_text())
    for key in ("input_smiles", "capped_smiles", "openff_forcefield", "charge_method", "conformer",
                "toolkit_versions", "git_commit", "date", "fitted_terms", "backbone_mode", "charge_correction",
                "ca_handedness", "host_forcefield"):
        assert key in prov, key
    assert prov["toolkit_versions"].get("openff-toolkit")
    assert len(prov["conformer"]["coordinates_angstrom"]) == res.capped.mol.GetNumAtoms()
    endpoint = json.loads(paths["endpoint"].read_text())
    assert [a["name"] for a in endpoint["atoms"]] == [a["name"] for a in res.atoms]
    assert endpoint["backbone_mode"] == mode


@pytest.mark.skipif(not QPREP.exists(), reason="qprep binary not built")
@pytest.mark.parametrize("code,mode", CASES)
@pytest.mark.parametrize("context", [("ALA", "PRO"), ("GLY", "GLY"), ("PRO", "SER"), None])
def test_qprep_builds_topology(built, tmp_path, code, mode, context):
    """qprep finds every parameter for capped peptides around X, with an integral total charge."""
    res, paths = built[(code, mode)]
    smi = nc.TEST_RESIDUES[code][1]
    rename = nc.TEST_RESIDUES[code][2]
    if context is None:
        pdb = paths["capped_pdb"].read_text()
    else:
        seq = [(context[0], nc.CANONICAL_SMILES[context[0]]), (code, smi), (context[1], nc.CANONICAL_SMILES[context[1]])]
        mol, labels = nc.build_peptide(seq, rename={code: rename} if rename else None)
        pdb = nc.peptide_pdb(mol, labels)
    prm = nc.merge_prm(HOST.with_suffix(".prm"), [paths["prm"]], tmp_path / "merged.prm")
    out = nc.run_qprep_check(tmp_path, pdb, [HOST.with_suffix(".lib"), paths["lib"]], prm, QPREP)
    assert out["topology_written"], out["output"][-2000:]
    assert not out["missing"], out["missing"][:10]
    assert not out["errors"], out["errors"]
    assert out["total_charge"] == 0.0


@pytest.mark.skipif(not QPREP.exists(), reason="qprep binary not built")
def test_openff_mode_cannot_chain_two_ncaas(built, tmp_path):
    """Documented limitation: openff-mode junctions are generated against host neighbours only."""
    code = "ABA"
    res, paths = built[(code, "openff")]
    smi = nc.TEST_RESIDUES[code][1]
    mol, labels = nc.build_peptide([(code, smi), (code, smi)])
    prm = nc.merge_prm(HOST.with_suffix(".prm"), [paths["prm"]], tmp_path / "merged.prm")
    out = nc.run_qprep_check(tmp_path, nc.peptide_pdb(mol, labels), [HOST.with_suffix(".lib"), paths["lib"]], prm, QPREP)
    assert any("ABAC" in line and "ABAN" in line for line in out["missing"])


@pytest.mark.slow
def test_am1bcc_charges_route():
    """AM1-BCC path works and is recorded (conformer-dependent, unlike NAGL)."""
    res = nc.build_residue("ABA", nc.TEST_RESIDUES["ABA"][1], charge_method="am1bcc")
    assert "AM1-BCC" in res.provenance["charge_method"]
    assert sum(Decimal(f"{a['charge']:.4f}") for a in res.atoms) == 0
