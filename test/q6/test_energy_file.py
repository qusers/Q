"""An energy file without an FEP file is refused at input.

The energy file holds only the Q-atom energies of the FEP states. Without an
FEP file the arrays it is written from were never allocated, and qdyn crashed
with a segmentation fault at the first energy write.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA = PROJECT_ROOT / "test" / "data"
QDYN = Path(os.environ.get("QDYN", PROJECT_ROOT / "src" / "q6" / "bin" / "q6" / "qdyn"))

pytestmark = pytest.mark.skipif(not QDYN.is_file(), reason="qdyn not found (set QDYN)")

TEMPLATE = """\
[MD]
steps                     20
stepsize                  1.0
temperature               298
bath_coupling             10
random_seed               971
initial_temperature       298
separate_scaling          on
shake_solvent             on
shake_hydrogens           off
lrf                       on

[cut_offs]
solute_solute             10
solute_solvent            10
solvent_solvent           10
q_atom                    99
lrf                       99

[intervals]
non_bond                  25
output                    10
temperature               10
energy                    10
trajectory                0

[files]
topology                  {topology}
final                     final.re
energy                    md.en
{fep}
"""


def _run(workdir: Path, text: str, files: list[Path]) -> subprocess.CompletedProcess:
    workdir.mkdir()
    for f in files:
        shutil.copy(f, workdir / f.name)
    (workdir / "md.inp").write_text(text)
    return subprocess.run(
        [str(QDYN), "md.inp"], cwd=workdir, text=True, capture_output=True, timeout=600
    )


def test_energy_file_without_fep_file_is_refused(tmp_path):
    top = DATA / "topology" / "ala_wat.top"
    result = _run(tmp_path / "run", TEMPLATE.format(topology=top.name, fep=""), [top])
    log = result.stdout + result.stderr
    assert result.returncode != 0
    assert "An energy file needs an FEP file" in log
    assert "Segmentation fault" not in log and "SIGSEGV" not in log
    assert not (tmp_path / "run" / "md.en").exists() or (tmp_path / "run" / "md.en").stat().st_size == 0


def test_energy_file_with_fep_file_is_written(tmp_path):
    top = DATA / "topology" / "benzene-water.top"
    fep = DATA / "inputs" / "FEP_benzene.fep"
    text = TEMPLATE.format(topology=top.name, fep=f"fep                       {fep.name}\n\n[lambdas]\n0.5 0.5")
    result = _run(tmp_path / "run", text, [top, fep])
    log = result.stdout + result.stderr
    assert result.returncode == 0, log[-3000:]
    assert "terminated normally" in log
    assert (tmp_path / "run" / "md.en").stat().st_size > 0
