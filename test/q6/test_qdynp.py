"""qdynp, the MPI build of qdyn, on runs with and without an FEP file.

Without an FEP file rank 0 never allocated the Q-atom arrays, and init_nodes
broadcast them with size() of an unallocated array. qdynp then failed in
MPI_Bcast: MPI_ERR_TRUNCATE with one OpenMPI, a segmentation fault with another.

Each run is compared with the serial qdyn on the same input: the final energy
summary has to be the same to every printed digit.

Set QDYNP to the qdynp binary and have mpirun on the PATH; otherwise the tests
are skipped. QDYN defaults to src/q6/bin/q6/qdyn.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA = PROJECT_ROOT / "test" / "data"
QDYN = Path(os.environ.get("QDYN", PROJECT_ROOT / "src" / "q6" / "bin" / "q6" / "qdyn"))
QDYNP = Path(os.environ["QDYNP"]) if os.environ.get("QDYNP") else None
RANKS = 2

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(
        QDYNP is None or not QDYNP.is_file() or shutil.which("mpirun") is None,
        reason="set QDYNP to the qdynp binary and put mpirun on the PATH",
    ),
    pytest.mark.skipif(not QDYN.is_file(), reason="serial qdyn not found (set QDYN)"),
]

MD_BLOCK = """\
[MD]
steps                     100
stepsize                  1.0
temperature               298
bath_coupling             10
random_seed               971
initial_temperature       298
separate_scaling          on
constrain_solvent         on
constrain_hydrogens       on
constraint_algorithm      lincs settle
lrf                       on

[cut_offs]
solute_solute             10
solute_solvent            10
solvent_solvent           10
q_atom                    99
lrf                       99

[intervals]
non_bond                  25
output                    25
temperature               25
energy                    {energy}
trajectory                0

[files]
topology                  {topology}
final                     final.re
"""

PLAIN = MD_BLOCK.format(energy=0, topology="ala_wat.top")

FEP = (
    MD_BLOCK.format(energy=10, topology="benzene-water.top")
    + "energy                    md.en\n"
    + "fep                       FEP_benzene.fep\n\n"
    + "[lambdas]\n0.500 0.500\n"
)


def _final_summary(log: str) -> str:
    start = log.find("FINAL  Energy summary")
    assert start >= 0, log[-3000:]
    return log[start : log.find("=====", start + 30)]


def _run(workdir: Path, command: list[str], text: str, files: list[Path]) -> str:
    workdir.mkdir()
    for f in files:
        shutil.copy(f, workdir / f.name)
    (workdir / "md.inp").write_text(text)
    result = subprocess.run(
        command + ["md.inp"], cwd=workdir, text=True, capture_output=True, timeout=600
    )
    log = result.stdout + result.stderr
    # mpirun prints "Primary job terminated normally" even when a rank crashed,
    # so require qdyn's own closing line and a zero exit status.
    assert result.returncode == 0, log[-3000:]
    assert "qdyn version" in log and "terminated normally." in log, log[-3000:]
    return log


@pytest.mark.parametrize(
    "text, files",
    [
        (PLAIN, [DATA / "topology" / "ala_wat.top"]),
        (FEP, [DATA / "topology" / "benzene-water.top", DATA / "inputs" / "FEP_benzene.fep"]),
    ],
    ids=["without_fep_file", "with_fep_file"],
)
def test_qdynp_matches_serial_qdyn(tmp_path, text, files):
    serial = _run(tmp_path / "serial", [str(QDYN)], text, files)
    parallel = _run(tmp_path / "mpi", ["mpirun", "-n", str(RANKS), str(QDYNP)], text, files)
    assert _final_summary(parallel) == _final_summary(serial)
