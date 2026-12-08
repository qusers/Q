"""Smooth water polarization restraint ([solvent] polarization_smooth on) and polarization_adaptation.

The original restraint gives each water in a shell a target angle from its rank
among the n waters of that shell. When a water enters or leaves a shell, n
changes and every target in the shell moves: the energy jumps without a force,
and the system heats up (a 15 A water sphere warmed by about 20 K/ps without a
thermostat). polarization_smooth makes the restraint a smooth function of the
coordinates (smooth shell weights and a smooth rank) and adds the matching
forces. In the sharp limit it is the original restraint. polarization_adaptation off (from PR #140)
keeps theta_corr fixed, so that the potential does not change during the run.
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[2]
QDYN = Path(os.environ.get("QDYN", PROJECT_ROOT / "src" / "q6" / "qdyn"))
TOPOLOGY = PROJECT_ROOT / "test" / "data" / "topology" / "ala_wat.top"

INPUT_TEMPLATE = """\
[MD]
steps                     {steps}
stepsize                  1.0
temperature               298
bath_coupling             {bath}
random_seed               971
initial_temperature       298
shake_solvent             on
shake_hydrogens           on

[cut-offs]
solute_solute             99
solute_solvent            99
solvent_solvent           99
q_atom                    99
lrf                       99

[solvent]
polarization              {polarization}
{solvent_lines}

[intervals]
non_bond                  25
output                    {output}
temperature               100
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

SMOOTH = "polarization_smooth       on"


def _run(workdir: Path, solvent_lines: str = "", steps: int = 10, output: int = 10,
         bath: float = 10.0, polarization: str = "on") -> str:
    workdir.mkdir()
    shutil.copy(TOPOLOGY, workdir / TOPOLOGY.name)
    (workdir / "md.inp").write_text(INPUT_TEMPLATE.format(
        steps=steps, output=output, bath=bath, polarization=polarization,
        solvent_lines=solvent_lines))
    result = subprocess.run([str(QDYN), "md.inp"], cwd=workdir, text=True,
                            capture_output=True, timeout=600)
    return result.stdout + result.stderr


def _polarization_energies(log: str) -> list[float]:
    # restraints   total  fix  slvnt_rad  slvnt_pol  shell  solute
    return [float(m.split()[4]) for m in re.findall(r"^restraints\s+.*$", log, re.M)]


def _total_energies(log: str) -> list[float]:
    return [float(v) for v in re.findall(r"^SUM\s+([-\d.]+)", log, re.M)]


def _theta_corr(log: str) -> list[list[float]]:
    tables = re.findall(r"shell    <n>    <theta>    theta_0 theta_corr\n((?:\s+\d+\s+.*\n)+)", log)
    return [[float(line.split()[4]) for line in t.strip().splitlines()] for t in tables]


def test_sharp_limit_is_the_original_restraint(tmp_path):
    original = _run(tmp_path / "original")
    sharp = _run(tmp_path / "sharp", f"{SMOOTH}\npolarization_switch_r     1e-6\n"
                                      "polarization_switch_theta 1e-6")
    for log in (original, sharp):
        assert "terminated normally" in log, log[-2000:]
    assert "Smooth polarization restraint" in sharp
    assert _polarization_energies(original)[0] == pytest.approx(_polarization_energies(sharp)[0], abs=0.01)
    assert _polarization_energies(original)[0] > 1.0


def test_smooth_restraint_conserves_energy(tmp_path):
    """Without a thermostat (bath_coupling 1e7): the smooth restraint drifts like no restraint."""
    kwargs = dict(steps=4000, output=200, bath=1.0e7)
    original = _run(tmp_path / "original", **kwargs)
    smooth = _run(tmp_path / "smooth", f"{SMOOTH}\npolarization_adaptation   off", **kwargs)
    off = _run(tmp_path / "off", polarization="off", **kwargs)
    drift = {}
    for name, log in (("original", original), ("smooth", smooth), ("off", off)):
        assert "terminated normally" in log, log[-2000:]
        e = _total_energies(log)
        assert len(e) >= 20
        drift[name] = abs(e[-1] - e[1])
    print("total energy drift over 4 ps (kcal/mol):", {k: round(v, 2) for k, v in drift.items()})
    assert drift["smooth"] < 2.0 * drift["off"] + 5.0
    assert drift["smooth"] < 0.05 * drift["original"]


def test_polarization_adapt_off_keeps_theta_corr(tmp_path):
    adapt = _run(tmp_path / "adapt", steps=400)
    fixed = _run(tmp_path / "fixed", "polarization_adaptation   off", steps=400)
    for log in (adapt, fixed):
        assert "terminated normally" in log, log[-2000:]
    assert "Polarization offset adaptation         : OFF (frozen)" in fixed
    corr_fixed = _theta_corr(fixed)
    assert len(corr_fixed) >= 3
    assert all(row == corr_fixed[0] for row in corr_fixed)
    assert _theta_corr(adapt)[-1] != _theta_corr(adapt)[0]


@pytest.mark.parametrize(
    "lines, polarization, message",
    [
        (SMOOTH, "off", "polarization_smooth on requires polarization on"),
        (f"{SMOOTH}\npolarization_switch_r     0", "on", "must be > 0"),
        (f"{SMOOTH}\npolarization_switch_theta -1", "on", "must be > 0"),
    ],
)
def test_bad_smooth_input_is_rejected(tmp_path, lines, polarization, message):
    log = _run(tmp_path / "bad", lines, polarization=polarization)
    assert "terminated normally" not in log
    assert message in log
