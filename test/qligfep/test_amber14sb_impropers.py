"""The impropers qprep builds from AMBER14sb.lib/.prm must be those of Amber's ff14SB.

The reference is tleap: ``resources/amber14sb_impropers`` holds one capped or terminal
peptide for every amino-acid residue of the library and the impropers of tleap's own
topologies (see ``build_peptides.py`` there). For every central atom, qprep has to give
the same force constant and the same dihedral axis.

Two things can go wrong in the Q files without any error message:

- qprep takes the first parameter line whose four atom types match in any order, so a
  line Amber means for one central atom can capture another (the ACE carbonyl carbon got
  1.1 instead of 10.5 kcal/mol from a nitrogen-centred entry);
- the library decides the axis: Q evaluates ``i j k l`` as the dihedral about ``j-k``
  with ``j`` the central atom, Amber ``i-j-k-l`` about ``j-k`` with ``k`` central.
"""

import collections
import json
import math
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from QligFEP.settings.settings import BIN, FF_DIR

RESOURCES = Path(__file__).parent / "resources" / "amber14sb_impropers"
PEPTIDES = RESOURCES / "peptides.pdb"

pytestmark = pytest.mark.skipif(
    not ((BIN / "qprep").exists() and (BIN / "qdyn").exists()),
    reason="qprep/qdyn binaries not compiled (cd src/q6 && make all)",
)


def _atoms(pdb: Path) -> list[tuple[str, str, np.ndarray]]:
    """(residue name, atom name, coordinates) of every atom."""
    return [
        (line[17:21].strip(), line[12:16].strip(), np.array([float(line[i : i + 8]) for i in (30, 38, 46)]))
        for line in pdb.read_text().splitlines()
        if line.startswith("ATOM")
    ]


def _reference() -> list[tuple[int, int, int, int, float]]:
    """Amber impropers ``(i, j, k, l, force constant)``, zero-based; k is the central atom."""
    return [
        (i - 1, j - 1, k - 1, l - 1, fc)  # noqa: E741
        for i, j, k, l, fc in json.loads((RESOURCES / "peptides.impropers.json").read_text())  # noqa: E741
        if fc > 0  # Amber also lists impropers whose force constant is zero
    ]


def _topology_section(lines: list[str], marker: str, width: int) -> tuple[list[list[str]], int]:
    """Records of ``width`` fields under the header line holding ``marker``, and the next line."""
    start = next(n for n, line in enumerate(lines) if marker in line)
    count, values, n = int(lines[start].split()[0]), [], start + 1
    while len(values) < count * width:
        values += lines[n].split()
        n += 1
    return [values[m * width : (m + 1) * width] for m in range(count)], n


@pytest.fixture(scope="module")
def peptides(tmp_path_factory):
    """Topology of the peptides, out of plane by a random 0.1 A so impropers carry energy."""
    workdir = tmp_path_factory.mktemp("amber14sb_impropers")
    noise = np.random.default_rng(11).normal(0.0, 0.1, (len(_atoms(PEPTIDES)), 3))
    lines, n = [], 0
    for line in PEPTIDES.read_text().splitlines():
        if line.startswith("ATOM"):
            x, y, z = (float(line[i : i + 8]) + noise[n][m] for m, i in enumerate((30, 38, 46)))
            line, n = f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}", n + 1
        lines.append(line)
    (workdir / "peptides.pdb").write_text("\n".join(lines) + "\n")
    atoms = _atoms(workdir / "peptides.pdb")
    coordinates = np.array([atom[2] for atom in atoms])
    centre = coordinates.mean(axis=0)
    radius = np.linalg.norm(coordinates - centre, axis=1).max() + 10.0
    (workdir / "qprep.inp").write_text(
        f"rl {FF_DIR / 'AMBER14sb.lib'}\nrprm {FF_DIR / 'AMBER14sb.prm'}\nrp peptides.pdb\n"
        f"boundary 1 {centre[0]:.3f} {centre[1]:.3f} {centre[2]:.3f} {radius:.1f}\n"
        "maketop peptides\nwritetop peptides.top\nq\n"
    )
    with (workdir / "qprep.inp").open() as stdin:
        qprep = subprocess.run(
            [str(BIN / "qprep")], stdin=stdin, cwd=workdir, text=True, capture_output=True, timeout=300
        )
    assert (workdir / "peptides.top").exists(), qprep.stdout[-3000:]

    topology = (workdir / "peptides.top").read_text().splitlines()
    impropers, end = _topology_section(topology, "No. of impropers, solute impr", 5)
    n_codes = int(topology[end].split()[0])
    constants = {int(line.split()[0]): float(line.split()[1]) for line in topology[end + 1 : end + 1 + n_codes]}
    # Q: i j k l is the dihedral about j-k, j is the central atom.
    q_impropers = [
        (int(i) - 1, int(j) - 1, int(k) - 1, int(l) - 1, constants[int(code)])  # noqa: E741
        for i, j, k, l, code in impropers  # noqa: E741
    ]
    return {"dir": workdir, "atoms": atoms, "x": coordinates, "impropers": q_impropers}


def _by_centre(impropers, centre: int, partner: int) -> dict[int, list[tuple[int, float]]]:
    """Central atom -> sorted (axis partner, force constant)."""
    table = collections.defaultdict(list)
    for improper in impropers:
        table[improper[centre]].append((improper[partner], improper[4]))
    return {atom: sorted(terms) for atom, terms in table.items()}


def _dihedral(x: np.ndarray, i: int, j: int, k: int, l: int) -> float:  # noqa: E741
    rji, rjk, rkl = x[i] - x[j], x[k] - x[j], x[l] - x[k]
    normal_j, normal_k = np.cross(rji, rjk), np.cross(rjk, rkl)
    cosine = normal_j @ normal_k / (np.linalg.norm(normal_j) * np.linalg.norm(normal_k))
    return math.acos(max(-1.0, min(1.0, cosine)))


def test_fixture_covers_the_amino_acid_residues():
    residues = {atom[0] for atom in _atoms(PEPTIDES)}
    assert {"ACE", "NME", "NHE", "HID", "HIE", "HIP", "PHE", "TYR", "TRP", "PRO", "HYP"} <= residues
    assert {"NPHE", "CPHE", "NHIP", "CHIP", "CHYP", "NPRO", "CPRO"} <= residues
    assert len(residues) >= 70


def test_every_centre_has_the_amber_force_constant_and_axis(peptides):
    atoms = peptides["atoms"]
    ours = _by_centre(peptides["impropers"], centre=1, partner=2)
    amber = _by_centre(_reference(), centre=2, partner=1)

    def describe(terms):
        return ", ".join(f"about {atoms[partner][1]} k={fc:g}" for partner, fc in terms) or "none"

    differences = sorted(
        {
            f"{atoms[centre][0]}:{atoms[centre][1]}: qprep {describe(ours.get(centre, []))}; "
            f"Amber {describe(amber.get(centre, []))}"
            for centre in set(ours) | set(amber)
            if ours.get(centre) != amber.get(centre)
        }
    )
    assert not differences, "\n".join(differences)


def test_qdyn_reports_the_amber_improper_energy(peptides):
    workdir = peptides["dir"]
    reference = sum(
        fc * (1.0 + math.cos(2.0 * _dihedral(peptides["x"], i, j, k, l) - math.pi))
        for i, j, k, l, fc in _reference()  # noqa: E741
    )
    assert reference > 20.0, "the distorted geometry should carry improper energy"

    (workdir / "sp.inp").write_text(
        "[MD]\nsteps 1\nstepsize 0.001\ntemperature 1\nbath_coupling 1\ninitial_temperature 1\n"
        "random_seed 1\nshake_solvent off\nshake_hydrogens off\nshake_solute off\nlrf off\n\n"
        "[cut-offs]\nsolute_solute 10\nsolute_solvent 10\nsolvent_solvent 10\nq_atom 10\n\n"
        "[intervals]\nnon_bond 1\noutput 1\nenergy 0\ntrajectory 0\n\n"
        "[files]\ntopology peptides.top\nfinal sp.re\n"
    )
    qdyn = subprocess.run(
        [str(BIN / "qdyn"), "sp.inp"], cwd=workdir, text=True, capture_output=True, timeout=300
    )
    log = qdyn.stdout + qdyn.stderr
    assert "terminated normally" in log, log[-3000:]
    # Energy summary at step 0; columns: el vdW bond angle torsion improper.
    summary = log.split("Energy summary at step      0")[1]
    improper = float(re.search(r"^solute\s+(.*)$", summary, re.MULTILINE).group(1).split()[5])
    assert improper == pytest.approx(reference, abs=0.02)
