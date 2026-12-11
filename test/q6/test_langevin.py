"""Opt-in Langevin thermostat ([MD] thermostat langevin).

Every atom is coupled to the bath on its own: after the force kick
v = c1*v + c2*sqrt(1/m)*N(0,1), with c1 = exp(-friction*stepsize) and
c2 = sqrt(kT*(1 - c1**2)). Keywords as in QGPU (PR #158): langevin_friction
(1/ps, default 1000/bath_coupling) and langevin_seed (default random_seed).
Unlike the Berendsen baths it heats a group that exchanges no energy with the
rest, such as a decoupled FEP end state. The default (berendsen) is unchanged;
plain runs are covered by the regression against feature/gcmc.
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
{thermostat_lines}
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


def _run(workdir: Path, thermostat_lines: str, steps: int, initial: float = TARGET_K,
         topology: Path = TOPOLOGY):
    workdir.mkdir()
    shutil.copy(topology, workdir / topology.name)
    text = INPUT_TEMPLATE.format(
        steps=steps, target=TARGET_K, initial=initial, thermostat_lines=thermostat_lines
    )
    (workdir / "md.inp").write_text(text.replace("ala_wat.top", topology.name))
    result = subprocess.run(
        [str(QDYN), "md.inp"], cwd=workdir, text=True, capture_output=True, timeout=300
    )
    return result.stdout + result.stderr


def _late_mean(log: str, label: str, skip_fraction: float = 0.5) -> float:
    values = [float(v) for v in re.findall(label + r"=\s*([-\d.]+)", log)]
    assert len(values) > 20, f"{label} was not reported"
    return mean(values[int(len(values) * skip_fraction):])


def test_langevin_heats_a_cold_system_to_the_target(tmp_path):
    log = _run(tmp_path / "on", "thermostat                langevin\nlangevin_friction         5",
               steps=6000, initial=10.0)
    assert "terminated normally" in log, log[-2000:]
    assert "Langevin thermostat on every atom: friction (1/ps) =     5.000, seed =       971" in log
    assert abs(_late_mean(log, "T_free") - TARGET_K) < 10.0
    assert abs(_late_mean(log, "T_free_solute") - TARGET_K) < 25.0


def test_langevin_keeps_an_isolated_molecule_at_the_target(tmp_path):
    """Benzene in vacuum: only the thermostat couples it to a bath.

    Also checks the default friction (1000/bath_coupling = 100 per ps).
    """
    log = _run(tmp_path / "vac", "thermostat                langevin", steps=20000,
               initial=10.0, topology=VACUUM)
    assert "terminated normally" in log, log[-2000:]
    assert "friction (1/ps) =   100.000" in log
    assert abs(_late_mean(log, "T_free", 0.25) - TARGET_K) < 25.0


def test_langevin_is_reproducible_and_seeded(tmp_path):
    lines = "thermostat                langevin\nlangevin_seed             42"
    a = _run(tmp_path / "a", lines, steps=500)
    b = _run(tmp_path / "b", lines, steps=500)
    c = _run(tmp_path / "c", "thermostat                langevin\nlangevin_seed             43", steps=500)
    for log in (a, b, c):
        assert "terminated normally" in log, log[-2000:]
    ra = (tmp_path / "a" / "final.re").read_bytes()
    assert ra == (tmp_path / "b" / "final.re").read_bytes()
    assert ra != (tmp_path / "c" / "final.re").read_bytes()


def test_explicit_berendsen_is_the_default(tmp_path):
    a = _run(tmp_path / "a", "", steps=200)
    b = _run(tmp_path / "b", "thermostat                Berendsen", steps=200)
    for log in (a, b):
        assert "terminated normally" in log, log[-2000:]
        assert "Langevin" not in log
    assert (tmp_path / "a" / "final.re").read_bytes() == (tmp_path / "b" / "final.re").read_bytes()


@pytest.mark.parametrize(
    "lines, message",
    [
        ("thermostat                nose", "thermostat must be berendsen or langevin"),
        ("thermostat                langevin\nlangevin_friction         0", "langevin_friction must be > 0"),
        ("thermostat                langevin\nlangevin_seed             -3", "langevin_seed must be > 0"),
    ],
)
def test_bad_thermostat_input_is_rejected(tmp_path, lines, message):
    log = _run(tmp_path / "bad", lines, steps=10)
    assert "terminated normally" not in log
    assert message in log
