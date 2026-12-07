"""Endpoint-energy validation of QresFEP dual topologies (validation-ladder steps 2-4).

The end-to-end tests build the reference peptide of each mutation with the
production QresFEP code, evaluate it with ``qdyn`` and compare each end of the
hybrid with the pure wild type / mutant on the same coordinates; see
:mod:`QligFEP.validation.endpoint_energy`. They skip when the Q binaries are not
built (or cannot start, e.g. without the MPI runtime loaded).

The mutant residues are PyMOL mutagenesis output on ``tutorials/T4L/2LZM_prep.pdb``,
as ``setup_resFEP`` builds them. Proline is not covered: QresFEP does not support
it yet.
"""

import math
import struct
from pathlib import Path

import numpy as np
import pytest

from QligFEP.validation.endpoint_energy import (
    BONDED,
    DEFAULT_STRUCTURE,
    LOG_TOLERANCE,
    NONBONDED,
    TERMS,
    EndpointEnergyError,
    Term,
    _read_energy_file,
    binaries_available,
    build_case,
    evaluate_case,
    fep_removed_terms,
    format_result,
    read_fep_sections,
)

MUTANT_RESIDUES = Path(__file__).parent / "resources" / "t4l" / "endpoint_energy"

#: mutation -> mutant residue PDB
CASES = {
    "LEU39ALA": "ALA39.pdb",
    "PHE153LEU": "LEU153.pdb",
    "ASN55GLY": "GLY55.pdb",
    "GLY30ALA": "ALA30.pdb",
    "LYS16ALA": "ALA16.pdb",  # charge-changing
}

needs_q = pytest.mark.skipif(not binaries_available(), reason="Q binaries (qprep, qdyn) not available")


# ----------------------------------------------------------------------
# Unit tests (no binaries)
# ----------------------------------------------------------------------


def test_bonded_functional_forms():
    coords = np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0], [1.2, 1.0, 0.0], [1.2, 1.0, 1.0]])
    bond = Term("bond", (1, 2), (600.0, 1.0))
    assert bond.energy(coords) == pytest.approx(0.5 * 600.0 * 0.2**2)
    angle = Term("angle", (1, 2, 3), (100.0, 100.0, 0.0, 0.0))
    assert angle.energy(coords) == pytest.approx(0.5 * 100.0 * math.radians(10.0) ** 2)
    # dihedral 1-2-3-4 is 90 degrees here
    torsion = Term("torsion", (1, 2, 3, 4), (2.0, 2.0, 180.0, 1.0))
    assert torsion.energy(coords) == pytest.approx(2.0 * (1 + math.cos(2 * math.pi / 2 - math.pi)))
    improper = Term("improper", (1, 2, 3, 4), (10.5, 180.0))
    assert improper.energy(coords, improper_type=2) == pytest.approx(10.5 * (1 + math.cos(math.pi - math.pi)))


def test_fep_removed_terms_reads_both_states(tmp_path):
    fep = tmp_path / "x.fep"
    fep.write_text(
        "[FEP]\nstates 2\n\n[change_angles]\n 21 19 36 0 0\n\n"
        "[change_torsions]\n 22 21 19 36 0 0 ! comment\n"
    )
    sections = read_fep_sections(fep)
    removed = fep_removed_terms(sections, 1)
    assert removed["angle"] == {(21, 19, 36)}
    assert removed["torsion"] == {(22, 21, 19, 36)}

    fep.write_text("[FEP]\nstates 2\n[change_angles]\n 21 19 36 0 3\n")
    with pytest.raises(EndpointEnergyError, match="redefines"):
        fep_removed_terms(read_fep_sections(fep), 1)


def test_energy_file_reader(tmp_path):
    def record(payload):
        return struct.pack("<i", len(payload)) + payload + struct.pack("<i", len(payload))

    frame = b""
    for state in (1, 2):
        values = [0.5, 10.0 * state, 1, 2, 3, 4, -5.0 * state, 6.0 * state] + [0.0] * 7
        frame += record(struct.pack("<i15d", state, *values))
    frame += record(b"")
    path = tmp_path / "x.en"
    path.write_bytes(frame)
    states = _read_energy_file(path, 2)
    assert states[1] == {"bond": 1, "angle": 2, "torsion": 3, "improper": 4, "el": -10.0, "vdW": 12.0}


def test_proline_is_refused(tmp_path):
    with pytest.raises(EndpointEnergyError, match="[Pp]roline"):
        build_case("ALA39PRO", DEFAULT_STRUCTURE, "A", MUTANT_RESIDUES / "ALA39.pdb", tmp_path)


# ----------------------------------------------------------------------
# End-to-end (qprep + qdyn)
# ----------------------------------------------------------------------


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    cache = {}

    def get(mutation):
        if mutation not in cache:
            case = build_case(
                mutation, DEFAULT_STRUCTURE, "A", MUTANT_RESIDUES / CASES[mutation],
                tmp_path_factory.mktemp("endpoint"),
            )
            result = evaluate_case(case)
            print(format_result(result, case))
            cache[mutation] = result
        return cache[mutation]

    return get


@needs_q
@pytest.mark.integration
@pytest.mark.slow
@pytest.mark.parametrize("mutation", list(CASES))
class TestEndpointEnergy:
    def test_python_evaluator_matches_qdyn(self, results, mutation):
        """The term-by-term evaluator reproduces qdyn's bonded totals (log precision)."""
        for end in results(mutation).ends.values():
            for kind in BONDED:
                assert end.python_check[kind] <= 0.0051, (end.end, kind)

    def test_endpoints_recover_pure_hamiltonian(self, results, mutation):
        """Step 2: each end equals the pure endpoint plus only the ghost-branch bonded terms."""
        for end in results(mutation).ends.values():
            assert end.solute_nonbonded_equal
            assert not end.discrepancies, [vars(n) for n in end.discrepancies]
            for term in TERMS:
                assert end.unexpected[term] == 0.0
                tolerance = 1e-6 if term in NONBONDED else LOG_TOLERANCE
                assert abs(end.residual[term]) < tolerance, (end.end, term, end.residual[term])
            # nonbonded: no deliberate deviation at all
            for term in NONBONDED:
                assert abs(end.delta[term]) < 1e-6, (end.end, term)

    def test_lj_precision_artefact_is_small(self, results, mutation):
        """Topology LJ (2 d.p.) vs FEP LJ (4 d.p.): known, small, vdW only."""
        for end in results(mutation).ends.values():
            assert abs(end.lj_precision["el"]) < 1e-9
            assert abs(end.lj_precision["vdW"]) < 0.01

    def test_no_cross_branch_nonbonded(self, results, mutation):
        """Step 3: no WT-only x mutant-only interaction, in the engine, with full charges and LJ."""
        result = results(mutation)
        assert not result.unexcluded_pairs
        assert abs(result.probe["excluded_el"]) < 1e-6
        assert abs(result.probe["excluded_vdW"]) < 1e-6
        # the probe is sensitive: without [excluded_pairs] the branches interact
        assert abs(result.probe["control_vdW"]) > 1.0

    def test_cross_branch_bonded_terms_neutralised(self, results, mutation):
        """Step 4: every bonded term spanning both branches is removed or has zero force constant."""
        result = results(mutation)
        assert result.cross_terms, "a dual topology always has cross-branch angles through CA"
        assert not result.active_cross_terms, [vars(c) for c in result.active_cross_terms]

    def test_stages_share_their_intermediate(self, results, mutation):
        """Stage 1's end state and stage 2's start state are the same Hamiltonian."""
        gap = results(mutation).intermediate_gap
        assert max(abs(v) for v in gap.values()) < 1e-6
