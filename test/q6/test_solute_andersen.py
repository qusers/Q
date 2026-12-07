"""Opt-in Andersen thermostat for the solute ([MD] solute_andersen N).

Q's Berendsen baths rescale velocities and cannot heat a solute that exchanges no
energy with its surroundings, such as a fully decoupled FEP end state: a
decoupled, tethered water stayed frozen at its tether point. With
``solute_andersen N`` the velocities of the free solute atoms are redrawn from
the Maxwell distribution every N steps and the solute is left out of the
Berendsen scaling. Without the keyword nothing changes (covered by the plain-run
regression against feature/gcmc).
"""

import os
import re
import shutil
import subprocess
from pathlib import Path
from statistics import mean

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[2]
QDYN = Path(os.environ.get("QDYN", PROJECT_ROOT / "src" / "q6" / "qdyn"))
TOPOLOGY = PROJECT_ROOT / "test" / "data" / "topology" / "ala_wat.top"
VACUUM = PROJECT_ROOT / "test" / "data" / "topology" / "benzene-vacuum.top"
TARGET_K = 298.0

INPUT_TEMPLATE = """\
[MD]
steps                     {steps}
stepsize                  1.0
temperature               {target}
bath_coupling             10
random_seed               971
initial_temperature       {initial}
{andersen_lines}
shake_solvent             on
shake_hydrogens           off

[cut-offs]
solute_solute             10
solute_solvent            10
solvent_solvent           10
q_atom                    99
lrf                       99

[intervals]
non_bond                  25
output                    1000
temperature               10
energy                    0
trajectory                0

[files]
topology                  ala_wat.top
final                     final.re
"""

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(not QDYN.is_file(), reason="qdyn must be compiled in src/q6 (or set QDYN)"),
]


def _run(workdir: Path, andersen_lines: str, steps: int, initial: float = TARGET_K,
         topology: Path = TOPOLOGY):
    workdir.mkdir()
    shutil.copy(topology, workdir / topology.name)
    text = INPUT_TEMPLATE.format(
        steps=steps, target=TARGET_K, initial=initial, andersen_lines=andersen_lines
    )
    (workdir / "md.inp").write_text(text.replace("ala_wat.top", topology.name))
    result = subprocess.run(
        [str(QDYN), "md.inp"], cwd=workdir, text=True, capture_output=True, timeout=300
    )
    return result.stdout + result.stderr


def _late_solute_temperature(log: str) -> float:
    values = [float(v) for v in re.findall(r"T_free_solute=\s*([-\d.]+)", log)]
    assert len(values) > 20, "solute temperature was not reported"
    return mean(values[len(values) // 2 :])


def test_andersen_holds_the_solute_at_the_target_temperature(tmp_path):
    # start cold: the collisions alone must bring the solute to the target
    log = _run(tmp_path / "on", "solute_andersen           20", steps=6000, initial=10.0)
    assert "terminated normally" in log, log[-2000:]
    assert "Solute coupled to an Andersen heat bath: velocities redrawn every 20 steps, seed 1" in log
    assert abs(_late_solute_temperature(log) - TARGET_K) < 25.0


def test_andersen_does_not_heat_an_isolated_molecule(tmp_path):
    """Benzene in vacuum: only the collisions couple it to a bath.

    v holds the leapfrog half-step velocity; a collision that sets it to a
    Maxwell velocity without the half kick of the current force skips a
    restoring impulse every time and heats the stiff bonds (to ~2000 K here).
    """
    log = _run(tmp_path / "vac", "solute_andersen           20", steps=20000, topology=VACUUM)
    assert "terminated normally" in log, log[-2000:]
    values = [float(v) for v in re.findall(r"T_free=\s*([-\d.]+)", log)]
    assert len(values) > 1000
    assert abs(mean(values[len(values) // 4 :]) - TARGET_K) < 25.0


def test_andersen_is_reproducible_and_seeded(tmp_path):
    lines = "solute_andersen           5\nsolute_andersen_seed      42"
    a = _run(tmp_path / "a", lines, steps=500)
    b = _run(tmp_path / "b", lines, steps=500)
    c = _run(tmp_path / "c", "solute_andersen           5\nsolute_andersen_seed      43", steps=500)
    for log in (a, b, c):
        assert "terminated normally" in log, log[-2000:]
    ra = (tmp_path / "a" / "final.re").read_bytes()
    assert ra == (tmp_path / "b" / "final.re").read_bytes()
    assert ra != (tmp_path / "c" / "final.re").read_bytes()


def test_negative_interval_is_rejected(tmp_path):
    log = _run(tmp_path / "bad", "solute_andersen           -1", steps=10)
    assert "terminated normally" not in log
    assert "solute_andersen must be >= 0" in log
