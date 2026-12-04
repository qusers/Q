"""Engine tests for grand canonical Monte Carlo (GCMC) of water in qdyn.

The tests build their own small systems with qprep (``test/data/gcmc``):

* a TIP3P water sphere around two solute waters, one of them a set of Q-atoms,
  once without and once with a pool of ghost waters;
* a three-site solvent without any interactions. For this ideal gas the number
  of molecules in the GCMC region must follow a Poisson distribution with mean
  exp(B), which tests the acceptance rule itself.

What is covered: the ghost pool made by qprep, that ghosts leave energies,
forces and temperatures untouched, that the energies used for the moves agree
with the energies of the dynamics, the closed-mode wall, restart files, and the
checks on the input.

Not covered here: running under MPI (GCMC stops with an error there; set QDYNP
and have mpirun on the PATH to run that check) and the calibration of the
chemical potential for the spherical boundary, which needs long runs.
"""

import math
import os
import re
import shutil
import struct
import subprocess
from collections import Counter
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA = PROJECT_ROOT / "test" / "data" / "gcmc"

POOL = 20
REGION_RADIUS = 6.0

# Two TIP3P molecules as solute residues (the repository ignores *.pdb files
# outside a few folders, so the coordinates live here).
SOLUTE_PDB = """\
ATOM      1  O   CWT     1       0.000   0.000   0.000
ATOM      2  H1  CWT     1       0.914   0.283   0.000
ATOM      3  H2  CWT     1      -0.503   0.814   0.000
ATOM      4  O   CWT     2       2.900   0.400   0.200
ATOM      5  H1  CWT     2       2.417   1.226   0.200
ATOM      6  H2  CWT     2       2.221  -0.275   0.200
TER
"""


def _binary(name: str) -> Path:
    """Environment variable first, then the places the makefile leaves binaries."""
    from_env = os.environ.get(name.upper())
    if from_env:
        return Path(from_env)
    for candidate in (
        PROJECT_ROOT / "src" / "q6" / "bin" / "q6" / name,
        PROJECT_ROOT / "src" / "q6" / name,
    ):
        if candidate.is_file():
            return candidate
    on_path = shutil.which(name)
    return Path(on_path) if on_path else PROJECT_ROOT / "src" / "q6" / name


QDYN = _binary("qdyn")
QPREP = _binary("qprep")
QDYNP = Path(os.environ["QDYNP"]) if os.environ.get("QDYNP") else None

pytestmark = [
    pytest.mark.integration,
    pytest.mark.skipif(
        not (QDYN.is_file() and QPREP.is_file()),
        reason="qdyn and qprep must be compiled in src/q6 (or set QDYN and QPREP)",
    ),
]


# -----------------------------------------------------------------------------
# helpers
# -----------------------------------------------------------------------------


def _run_qprep(workdir: Path, script: str) -> str:
    result = subprocess.run(
        [str(QPREP)], input=script, cwd=workdir, text=True, capture_output=True, timeout=120
    )
    log = result.stdout + result.stderr
    (workdir / "qprep.log").write_text(log)
    assert "Topology successfully generated" in log, log[-2000:]
    return log


def _run_qdyn(workdir: Path, text: str, name: str = "md", ok: bool = True) -> str:
    (workdir / f"{name}.inp").write_text(text)
    result = subprocess.run(
        [str(QDYN), f"{name}.inp"], cwd=workdir, text=True, capture_output=True, timeout=600
    )
    log = result.stdout + result.stderr
    (workdir / f"{name}.log").write_text(log)
    if ok:
        assert "terminated normally" in log, log[-3000:]
    else:
        assert "terminated normally" not in log, "the run should have been refused"
    return log


def _read_topology(path: Path) -> dict:
    lines = path.read_text(errors="replace").splitlines()
    info: dict = {}
    for i, line in enumerate(lines):
        if "Total no. of atoms" in line:
            natom, nat_solute = (int(v) for v in line.split()[:2])
            values: list[float] = []
            j = i + 1
            while len(values) < 3 * natom:
                values.extend(float(v) for v in lines[j].split())
                j += 1
            info.update(natom=natom, nat_solute=nat_solute, coords=values[: 3 * natom])
        elif "Exclusion, solvent radii" in line:
            info["rwat"] = float(line.split()[1])
    info["nwat"] = (info["natom"] - info["nat_solute"]) // 3
    return info


def _read_records(path: Path) -> list[bytes]:
    """Records of a Fortran unformatted sequential file (4-byte markers)."""
    data = path.read_bytes()
    records, pos = [], 0
    while pos < len(data):
        (size,) = struct.unpack_from("<i", data, pos)
        records.append(data[pos + 4 : pos + 4 + size])
        pos += 8 + size
    return records


def _write_records(path: Path, records: list[bytes]) -> None:
    with path.open("wb") as handle:
        for record in records:
            marker = struct.pack("<i", len(record))
            handle.write(marker + record + marker)


def _restart_coordinates(path: Path) -> list[float]:
    record = _read_records(path)[0]
    (nat3,) = struct.unpack_from("<i", record)
    return list(struct.unpack_from(f"<{nat3}d", record, 4))


def _gcmc_record(path: Path) -> dict:
    """The water-state record that qdyn appends to a restart file."""
    for record in _read_records(path)[2:]:
        if len(record) >= 20 and struct.unpack_from("<i", record)[0] == 71436743:
            _, nwat, mode, _, _ = struct.unpack_from("<5i", record)
            return {"mode": mode, "states": list(struct.unpack_from(f"<{nwat}i", record, 20))}
    raise AssertionError(f"no GCMC record in {path}")


def _gcmc_log(path: Path) -> list[dict]:
    keys = ("step", "n_region", "n_on", "n_owned", "ins_try", "ins_acc", "del_try", "del_acc")
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split()
        row = {key: int(value) for key, value in zip(keys, fields)}
        row["potential"] = float(fields[8])
        rows.append(row)
    return rows


def _energy_summaries(log: str) -> list[str]:
    return re.findall(r"=+ +(?:FINAL +)?Energy summary.*?\n(.*?)\n={70,}\n", log, re.S)


def _potential_by_step(log: str) -> dict[int, float]:
    potentials = {}
    for match in re.finditer(r"Energy summary at step\s+(\d+) =+\n(.*?)\n={70,}\n", log, re.S):
        total = re.search(r"^SUM\s+(\S+)\s+(\S+)\s+(\S+)", match.group(2), re.M)
        potentials[int(match.group(1))] = float(total.group(2))
    return potentials


def _final_potential(log: str) -> float:
    block = re.search(r"FINAL +Energy summary.*?\n(.*?)\n={70,}\n", log, re.S).group(1)
    return float(re.search(r"^SUM\s+(\S+)\s+(\S+)\s+(\S+)", block, re.M).group(2))


def _water_input(
    *,
    steps: int,
    final: str = "final.re",
    restart: str | None = "relax.re",
    md: str = "",
    files: str = "",
    gcmc: str | None = None,
    extra: str = "",
    energy: int = 5,
) -> str:
    text = f"""\
[MD]
steps                     {steps}
stepsize                  1.0
temperature               298
bath_coupling             10
separate_scaling          on
lrf                       on
constrain_hydrogens       off
constrain_solute          off
{md}

[cut-offs]
solute_solute             10
solute_solvent            10
solvent_solvent           10
q_atom                    99
lrf                       99

[intervals]
non_bond                  25
output                    5
temperature               5
energy                    {energy}
trajectory                0

[files]
topology                  cwt_water.top
final                     {final}
fep                       cwt.fep
{"energy                    md.en" if energy else ""}
{"restart                   " + restart if restart else ""}
{files}

[lambdas]
0.5 0.5
{extra}
"""
    if gcmc is not None:
        text += f"\n[gcmc]\n{gcmc}\n"
    return text


def _gcmc_block(
    adams: float,
    moves: int = 20,
    pool: int | None = POOL,
    seed: int | None = 77,
    more: str = "",
) -> str:
    lines = [
        f"adams                     {adams}",
        f"radius                    {REGION_RADIUS}",
        "interval                  25",
        f"moves                     {moves}",
    ]
    if seed is not None:
        lines.append(f"seed                      {seed}")
    if pool is not None:
        lines.append(f"pool                      {pool}")
    if more:
        lines.append(more)
    return "\n".join(lines)


def _replace_key(block: str, key: str, *new_lines: str) -> str:
    """The block with the line of one key replaced (or dropped)."""
    kept = []
    for line in block.splitlines():
        if line.split()[0] == key:
            kept.extend(new_lines)
        else:
            kept.append(line)
    return "\n".join(kept)


# -----------------------------------------------------------------------------
# systems
# -----------------------------------------------------------------------------


def _make_water_topology(workdir: Path, pool: int) -> tuple[Path, str]:
    workdir.mkdir()
    for name in ("tip3p.lib", "tip3p.prm", "cwt.fep"):
        shutil.copy(DATA / name, workdir / name)
    (workdir / "cwt.pdb").write_text(SOLUTE_PDB)
    commands = [
        "rl tip3p.lib",
        "rprm tip3p.prm",
        "rp cwt.pdb",
        "boundary 1 0.0 0.0 0.0 12.0",
        "solvate 0.0 0.0 0.0 12.0 1 HOH",
    ]
    if pool:
        commands.append(f"gcmcpool {pool}")
    commands += ["maketop cwt_water", "writetop cwt_water.top", "q"]
    log = _run_qprep(workdir, "\n".join(commands) + "\n")
    return workdir / "cwt_water.top", log


@pytest.fixture(scope="module")
def water_system(tmp_path_factory) -> dict:
    """The water test system without and with a ghost pool, relaxed for 0.3 ps.

    The pooled system gets a restart file that is the plain one plus the ghost
    waters at rest, so both systems can be continued from the same state.
    """
    base = tmp_path_factory.mktemp("gcmc_water")
    plain_top, plain_log = _make_water_topology(base / "plain", 0)
    pooled_top, pooled_log = _make_water_topology(base / "pooled", POOL)

    plain = base / "plain"
    _run_qdyn(
        plain,
        _water_input(
            steps=300,
            final="relax.re",
            restart=None,
            md="random_seed               4711\ninitial_temperature       298",
            energy=0,
        ),
        name="relax",
    )

    records = _read_records(plain / "relax.re")
    (nat3_plain,) = struct.unpack_from("<i", records[0])
    topology = _read_topology(pooled_top)
    ghosts = topology["coords"][nat3_plain:]
    nat3 = struct.pack("<i", 3 * topology["natom"])
    coordinates = nat3 + records[0][4:] + struct.pack(f"<{len(ghosts)}d", *ghosts)
    velocities = nat3 + records[1][4:] + struct.pack(f"<{len(ghosts)}d", *([0.0] * len(ghosts)))
    _write_records(base / "pooled" / "relax.re", [coordinates, velocities] + records[2:])

    return {
        "plain": plain,
        "pooled": base / "pooled",
        "plain_top": plain_top,
        "pooled_top": pooled_top,
        "plain_log": plain_log,
        "pooled_log": pooled_log,
    }


def _pooled_run_dir(water_system: dict, tmp_path: Path) -> Path:
    workdir = tmp_path / "run"
    workdir.mkdir()
    for name in ("cwt_water.top", "cwt.fep", "relax.re"):
        shutil.copy(water_system["pooled"] / name, workdir / name)
    return workdir


@pytest.fixture(scope="module")
def ideal_system(tmp_path_factory) -> dict:
    workdir = tmp_path_factory.mktemp("gcmc_ideal")
    for name in ("ideal.lib", "ideal.prm"):
        shutil.copy(DATA / name, workdir / name)
    _run_qprep(
        workdir,
        "rl ideal.lib\nrprm ideal.prm\nboundary 1 0.0 0.0 0.0 12.0\n"
        "solvate 0.0 0.0 0.0 4.0 1 HOH\ngcmcpool 30\nmaketop ideal\nwritetop ideal.top\nq\n",
    )
    return {"dir": workdir, "nwat": _read_topology(workdir / "ideal.top")["nwat"]}


def _ideal_input(*, steps: int, adams: float, pool: int, more: str = "") -> str:
    """No interactions, a flat boundary potential and a step too short to move anything.

    The step matters: without forces a molecule flies straight, and with a longer
    step one of them would sooner or later leave the open region for good.
    """
    return f"""\
[MD]
steps                     {steps}
stepsize                  0.0001
temperature               298
bath_coupling             10
random_seed               11
initial_temperature       298

[cut-offs]
solvent_solvent           10

[solvent]
radius                    12.0
polarization              off
morse_depth               0.0

[intervals]
non_bond                  1
output                    {steps}
temperature               1
energy                    0
trajectory                0

[files]
topology                  ideal.top
final                     final.re

[gcmc]
adams                     {adams}
radius                    5.0
pool                      {pool}
interval                  1
moves                     10
seed                      2026
{more}
"""


# -----------------------------------------------------------------------------
# qprep: the ghost pool
# -----------------------------------------------------------------------------


def test_qprep_pool_is_appended_without_changing_the_sphere(water_system):
    plain = _read_topology(water_system["plain_top"])
    pooled = _read_topology(water_system["pooled_top"])

    assert pooled["nwat"] == plain["nwat"] + POOL
    assert pooled["rwat"] == plain["rwat"], "the ghosts must not enlarge the solvent sphere"
    shared = 3 * plain["natom"]
    assert pooled["coords"][:shared] == plain["coords"], "the real atoms must not move"

    ghosts = pooled["coords"][shared:]
    molecules = {tuple(ghosts[9 * i : 9 * i + 9]) for i in range(POOL)}
    assert len(molecules) == 1, "all ghosts are copies of one solvent molecule"
    waters = [tuple(plain["coords"][i : i + 9]) for i in range(3 * plain["nat_solute"], shared, 9)]
    assert molecules.pop() in waters
    assert f"The last {POOL:6d} solvent molecules are GCMC ghosts" in water_system["pooled_log"]


# -----------------------------------------------------------------------------
# ghosts are invisible
# -----------------------------------------------------------------------------


def test_ghost_waters_do_not_change_the_dynamics(water_system, tmp_path):
    """A system with a ghost pool must follow the system without it.

    This covers every place a ghost could leak in: pair lists and LRF, Q-atom
    energies, the boundary restraints, SETTLE and the temperature (a ghost must
    not be counted as six degrees of freedom). With gfortran the two runs agree
    bit for bit, energy file included; the tolerances below only leave room for
    compilers that sum in a different order when the arrays differ in length.
    """
    plain = water_system["plain"]
    plain_log = _run_qdyn(plain, _water_input(steps=100), name="md")

    pooled = _pooled_run_dir(water_system, tmp_path)
    pooled_log = _run_qdyn(pooled, _water_input(steps=100, gcmc=_gcmc_block(0.0, moves=0)))

    assert re.search(rf"Ghost waters in the pool\s+=\s+{POOL}\b", pooled_log)

    def numbers(text: str) -> list[float]:
        return [float(value) for value in re.findall(r"-?\d+\.\d+", text)]

    plain_blocks, pooled_blocks = _energy_summaries(plain_log), _energy_summaries(pooled_log)
    assert len(plain_blocks) == len(pooled_blocks) > 10
    for plain_block, pooled_block in zip(plain_blocks, pooled_blocks):
        assert "Q-atom energies" in plain_block
        assert numbers(pooled_block) == pytest.approx(numbers(plain_block), abs=0.011)
    temperatures = r"^Temperature at step.*$|^\s+T_free_solute=.*$"
    plain_temperatures = numbers("\n".join(re.findall(temperatures, plain_log, re.M)))
    pooled_temperatures = numbers("\n".join(re.findall(temperatures, pooled_log, re.M)))
    assert len(plain_temperatures) > 40
    assert pooled_temperatures == pytest.approx(plain_temperatures, abs=0.11)

    plain_final = _read_records(plain / "final.re")
    pooled_final = _read_records(pooled / "final.re")
    (nat3,) = struct.unpack_from("<i", plain_final[0])
    for record, what in ((0, "coordinates"), (1, "velocities")):
        real_atoms = struct.unpack_from(f"<{nat3}d", pooled_final[record], 4)
        reference = struct.unpack_from(f"<{nat3}d", plain_final[record], 4)
        worst = max(abs(a - b) for a, b in zip(real_atoms, reference))
        assert worst < 1.0e-6, f"{what} of the real atoms differ by {worst}"

    states = _gcmc_record(pooled / "final.re")["states"]
    assert states.count(0) == POOL and states[-POOL:] == [0] * POOL


# -----------------------------------------------------------------------------
# moves on real water
# -----------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("adams", "mode", "direction"),
    [(30.0, "open", "ins_acc"), (-35.0, "open", "del_acc"), (-35.0, "closed", "del_acc")],
)
def test_trial_energies_agree_with_the_dynamics(water_system, tmp_path, adams, mode, direction):
    """After every batch the energy kept by GCMC is the energy of the MD step.

    A stale pair list after a rejected move, a forgotten ghost or a water left
    half switched would all show up here. Steps on which the polarisation
    restraint updates its running average (every 100) are left out, because the
    dynamics then already uses the new average.
    """
    workdir = _pooled_run_dir(water_system, tmp_path)
    log = _run_qdyn(
        workdir,
        _water_input(steps=300, gcmc=_gcmc_block(adams, more=f"mode                      {mode}")),
    )
    rows = _gcmc_log(workdir / "gcmc.log")
    potentials = _potential_by_step(log)

    assert len(rows) == 12
    assert rows[-1][direction] >= 1, "the test needs accepted moves"
    compared = 0
    for row in rows:
        if row["step"] % 100 == 0 and row["step"] > 0:
            continue
        assert abs(row["potential"] - potentials[row["step"]]) < 0.006
        compared += 1
    assert compared >= 9

    last = rows[-1]
    states = _gcmc_record(workdir / "final.re")["states"]
    assert states.count(0) == POOL - last["ins_acc"] + last["del_acc"]
    assert len(states) - states.count(0) == last["n_on"]
    if mode == "closed":
        assert states.count(1) == last["n_owned"]
    else:
        assert states.count(1) == 0
    assert "GCMC SUMMARY" in log


def test_overlap_screen_keeps_the_bookkeeping_consistent(water_system, tmp_path):
    workdir = _pooled_run_dir(water_system, tmp_path)
    log = _run_qdyn(
        workdir,
        _water_input(steps=200, gcmc=_gcmc_block(-35.0, more="overlap_cutoff            1.5")),
    )
    assert re.search(r"Overlap pre-screen distance\s+=\s+1\.5", log)
    rows = _gcmc_log(workdir / "gcmc.log")
    potentials = _potential_by_step(log)
    for row in rows:
        if row["step"] % 100 == 0 and row["step"] > 0:
            continue
        assert abs(row["potential"] - potentials[row["step"]]) < 0.006
    assert rows[-1]["del_acc"] >= 1


def _trial_log(path: Path) -> list[dict]:
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        step, move, n_region, r, du, acc = line.split()
        rows.append(
            {"step": int(step), "move": int(move), "n_region": int(n_region),
             "r": float(r), "dU": float(du), "acc": int(acc)}
        )
    return rows


def test_trial_log_matches_the_batch_log(water_system, tmp_path):
    """Every trial is logged once, and its accept flag matches the batch counters."""
    workdir = _pooled_run_dir(water_system, tmp_path)
    _run_qdyn(
        workdir,
        _water_input(steps=300, files="gcmc_trials               trials.log",
                     gcmc=_gcmc_block(30.0)),
    )
    rows = _gcmc_log(workdir / "gcmc.log")
    trials = _trial_log(workdir / "trials.log")
    last = rows[-1]
    assert len(trials) == last["ins_try"] + last["del_try"]
    assert sum(t["acc"] for t in trials if t["move"] == 1) == last["ins_acc"] >= 1
    assert sum(t["acc"] for t in trials if t["move"] == -1) == last["del_acc"]
    assert all(0.0 <= t["r"] <= REGION_RADIUS for t in trials)


def test_accept_off_leaves_the_dynamics_alone(water_system, tmp_path):
    """With accept off every trial is evaluated and logged but none is kept.

    The run must then follow a run with moves 0 bit for bit: energy file,
    coordinates and velocities. B is set so high that insertions would be
    accepted if the switch did not hold them back.
    """
    reference = tmp_path / "moves0"
    reference.mkdir()
    trial = tmp_path / "accept_off"
    trial.mkdir()
    for workdir in (reference, trial):
        for name in ("cwt_water.top", "cwt.fep", "relax.re"):
            shutil.copy(water_system["pooled"] / name, workdir / name)
    _run_qdyn(reference, _water_input(steps=300, gcmc=_gcmc_block(30.0, moves=0)))
    log = _run_qdyn(
        trial,
        _water_input(steps=300, files="gcmc_trials               trials.log",
                     gcmc=_gcmc_block(30.0, more="accept                    off")),
    )
    assert "evaluated but never accepted" in log

    trials = _trial_log(trial / "trials.log")
    assert len(trials) == 12 * 20
    assert not any(t["acc"] for t in trials)
    assert {t["move"] for t in trials} == {1, -1}
    beta = 1.0 / (0.001986 * 298.0)
    assert any(
        30.0 - math.log(t["n_region"] + 1) - beta * t["dU"] >= 0 for t in trials if t["move"] == 1
    ), "the test needs insertions that would be accepted"
    last = _gcmc_log(trial / "gcmc.log")[-1]
    assert last["ins_acc"] == last["del_acc"] == 0

    assert (trial / "md.en").read_bytes() == (reference / "md.en").read_bytes()
    trial_final, reference_final = _read_records(trial / "final.re"), _read_records(reference / "final.re")
    assert trial_final[0] == reference_final[0], "coordinates differ"
    assert trial_final[1] == reference_final[1], "velocities differ"


@pytest.fixture(scope="module")
def arithmetic_system(tmp_path_factory) -> Path:
    """The pooled water system with the arithmetic rule and charge-group cut-offs.

    These are the AMBER settings QligFEP uses (vdw_rule arithmetic,
    switch_atoms off), so the fast trial energy is checked on both cut-off rules.
    """
    workdir = tmp_path_factory.mktemp("gcmc_arithmetic") / "pooled"
    workdir.mkdir()
    shutil.copy(DATA / "tip3p.lib", workdir / "tip3p.lib")
    prm = (DATA / "tip3p.prm").read_text()
    prm = prm.replace("vdw_rule    geometric", "vdw_rule    arithmetic")
    prm = prm.replace("switch_atoms  on ", "switch_atoms  off")
    prm = re.sub(r"(?m)^OT +762\.89.*$", "OT        1.7683     1.7683    0.1520     1.7683     0.1520       15.9994 1 ! TIP3P", prm)
    (workdir / "tip3p.prm").write_text(prm)
    fep = (DATA / "cwt.fep").read_text()
    fep = re.sub(r"(?m)^OT +762\.89.*$", "OT     1.7683     0.1520    0.0    0.0    1.7683    0.1520    15.9994", fep)
    (workdir / "cwt.fep").write_text(fep)
    (workdir / "cwt.pdb").write_text(SOLUTE_PDB)
    log = _run_qprep(
        workdir,
        "\n".join([
            "rl tip3p.lib", "rprm tip3p.prm", "rp cwt.pdb",
            "boundary 1 0.0 0.0 0.0 12.0", "solvate 0.0 0.0 0.0 12.0 1 HOH",
            f"gcmcpool {POOL}", "maketop cwt_water", "writetop cwt_water.top", "q",
        ]) + "\n",
    )
    assert "any atoms" in log
    return workdir


def _system_dir(request, water_system, tmp_path: Path, system: str) -> tuple[Path, str | None, str]:
    """Run directory, restart file and extra [MD] lines for one test system."""
    if system == "geometric_switch":
        return _pooled_run_dir(water_system, tmp_path), "relax.re", ""
    source = request.getfixturevalue("arithmetic_system")
    workdir = tmp_path / "run"
    workdir.mkdir()
    for name in ("cwt_water.top", "cwt.fep"):
        shutil.copy(source / name, workdir / name)
    return workdir, None, "random_seed               4711\ninitial_temperature       298"


def _check_summary(log: str) -> tuple[int, float]:
    compared = int(re.search(r"Trials compared, fast vs full\s+=\s+(\d+)", log).group(1))
    largest = float(re.search(r"Largest \|fast - full\| trial energy\s+=\s+(\S+)", log).group(1))
    return compared, largest


@pytest.mark.parametrize("system", ["geometric_switch", "arithmetic_any_atom"])
@pytest.mark.parametrize("lrf", ["on", "off"])
@pytest.mark.parametrize("move", ["insert", "delete"])
def test_fast_trial_energy_matches_the_full_energy(request, water_system, tmp_path, system, lrf, move):
    """trial_energy check computes every trial both ways; the two must agree.

    A high B accepts insertions and B = -35 deletions, so the fast reference
    is also rebuilt after accepted moves. The arithmetic system starts from its
    qprep coordinates, where the cheapest insertion costs about 26 kcal/mol, so
    it needs a higher B for insertions. The CWT solute carries Q-atoms, so the
    solute-water, water-water and Q-atom-water pairs and the LRF exchange are all
    exercised.
    """
    workdir, restart, md = _system_dir(request, water_system, tmp_path, system)
    adams = -35.0 if move == "delete" else (30.0 if system == "geometric_switch" else 55.0)
    text = _water_input(
        steps=300, restart=restart, md=md,
        files="gcmc_trials               trials.log",
        gcmc=_gcmc_block(adams, more="trial_energy              check"),
    )
    text = text.replace("lrf                       on\n", f"lrf                       {lrf}\n")
    log = _run_qdyn(workdir, text)
    assert re.search(r"Trial energy\s+=\s+check", log)
    rows = _gcmc_log(workdir / "gcmc.log")
    assert rows[-1]["ins_acc"] + rows[-1]["del_acc"] >= 1, "the test needs accepted moves"
    compared, largest = _check_summary(log)
    assert compared >= 100
    assert largest < 1.0e-6, f"fast and full trial energies differ by {largest} kcal/mol"


@pytest.mark.parametrize("adams", [30.0, -35.0])
def test_fast_and_full_trial_energies_give_the_same_run(water_system, tmp_path, adams):
    """With the same seed, fast trials accept the same moves as full ones and the
    run is the same: the batch log, energies and final coordinates and velocities."""
    runs = {}
    for mode in ("full", "fast"):
        (tmp_path / mode).mkdir()
        workdir = _pooled_run_dir(water_system, tmp_path / mode)
        log = _run_qdyn(
            workdir,
            _water_input(steps=300, gcmc=_gcmc_block(adams, more=f"trial_energy              {mode}")),
        )
        runs[mode] = (workdir, log)
    full_dir, full_log = runs["full"]
    fast_dir, fast_log = runs["fast"]
    assert (fast_dir / "gcmc.log").read_text() == (full_dir / "gcmc.log").read_text()
    assert _energy_summaries(fast_log) == _energy_summaries(full_log)
    fast_final, full_final = _read_records(fast_dir / "final.re"), _read_records(full_dir / "final.re")
    assert fast_final[0] == full_final[0], "coordinates differ"
    assert fast_final[1] == full_final[1], "velocities differ"


@pytest.mark.parametrize(
    "setting",
    ["overlap_cutoff            1.5", "mode                      closed"],
    ids=["overlap_cutoff", "closed"],
)
@pytest.mark.parametrize("move", ["insert", "delete"])
def test_fast_trial_energy_matches_with_overlap_screen_and_closed_region(water_system, tmp_path, setting, move):
    """The same comparison with the overlap pre-screen (screened trials are not
    evaluated either way) and in closed mode, where an inserted water joins the
    region's own waters and so feels the wall."""
    workdir = _pooled_run_dir(water_system, tmp_path)
    adams = -35.0 if move == "delete" else 30.0
    log = _run_qdyn(
        workdir,
        _water_input(
            steps=300,
            gcmc=_gcmc_block(adams, more="trial_energy              check\n" + setting),
        ),
    )
    rows = _gcmc_log(workdir / "gcmc.log")
    assert rows[-1]["ins_acc"] + rows[-1]["del_acc"] >= 1, "the test needs accepted moves"
    compared, largest = _check_summary(log)
    assert compared >= 100
    assert largest < 1.0e-6, f"fast and full trial energies differ by {largest} kcal/mol"


@pytest.fixture(scope="module")
def protein_system(tmp_path_factory) -> Path:
    """T4 lysozyme (the T4L tutorial structure) in a 12 A AMBER14sb sphere
    centred in the active-site cleft (Glu11, Asp20, Thr26), with a ghost pool.
    The protein brings many-atom charge groups, excluded atoms beyond the
    sphere and solute-solute pairs, none of which the water systems have."""
    workdir = tmp_path_factory.mktemp("gcmc_protein")
    for name in ("AMBER14sb.lib", "AMBER14sb.prm"):
        shutil.copy(PROJECT_ROOT / "src" / "QligFEP" / "FF" / name, workdir / name)
    shutil.copy(PROJECT_ROOT / "tutorials" / "T4L" / "2LZM_prep.pdb", workdir / "t4l.pdb")
    centre = "38.83 18.82 12.06"
    _run_qprep(
        workdir,
        "\n".join([
            "rl AMBER14sb.lib", "rprm AMBER14sb.prm", "rp t4l.pdb",
            f"boundary 1 {centre} 12.0", f"solvate {centre} 12.0 1 HOH",
            f"gcmcpool {POOL}", "maketop t4l", "writetop t4l.top", "q",
        ]) + "\n",
    )
    return workdir


@pytest.mark.parametrize("move", ["insert", "delete"])
def test_fast_trial_energy_matches_next_to_a_protein(protein_system, tmp_path, move):
    """Fast and full trial energies agree in a protein's binding site, with
    QligFEP's settings (arithmetic rule, charge-group cut-offs, SHAKE on the
    solute hydrogens). No FEP file: no Q-atoms."""
    workdir = tmp_path / "run"
    workdir.mkdir()
    shutil.copy(protein_system / "t4l.top", workdir / "t4l.top")
    adams = -35.0 if move == "delete" else 30.0
    text = f"""\
[MD]
steps                     300
stepsize                  1.0
temperature               298
bath_coupling             10
random_seed               4711
initial_temperature       298
separate_scaling          on
lrf                       on
constrain_solvent         on
constrain_hydrogens       on
constraint_algorithm      shake settle

[cut-offs]
solute_solute             10
solute_solvent            10
solvent_solvent           10
q_atom                    99
lrf                       99

[intervals]
non_bond                  25
output                    50
temperature               50
energy                    0
trajectory                0

[files]
topology                  t4l.top
final                     final.re

[gcmc]
{_gcmc_block(adams, more="trial_energy              check")}
"""
    log = _run_qdyn(workdir, text)
    rows = _gcmc_log(workdir / "gcmc.log")
    assert rows[-1]["ins_acc"] + rows[-1]["del_acc"] >= 1, "the test needs accepted moves"
    compared, largest = _check_summary(log)
    assert compared >= 100
    assert largest < 1.0e-6, f"fast and full trial energies differ by {largest} kcal/mol"


def test_unknown_trial_energy_is_refused(water_system, tmp_path):
    workdir = _pooled_run_dir(water_system, tmp_path)
    log = _run_qdyn(
        workdir,
        _water_input(steps=50, gcmc=_gcmc_block(0.0, more="trial_energy              wrong")),
        ok=False,
    )
    assert "trial_energy must be full, fast or check" in log


# -----------------------------------------------------------------------------
# the acceptance rule
# -----------------------------------------------------------------------------


def _poisson_checks(counts: list[int], mean: float) -> None:
    n = len(counts)
    average = sum(counts) / n
    variance = sum((c - average) ** 2 for c in counts) / (n - 1)
    histogram = Counter(counts)
    # about five standard errors for ~40000 batches whose counts are weakly correlated
    assert abs(average - mean) < 0.06
    assert abs(variance - mean) < 0.15
    assert histogram[1] / histogram[0] == pytest.approx(mean, rel=0.15)
    assert histogram[2] / histogram[1] == pytest.approx(mean / 2, rel=0.10)


def test_ideal_gas_follows_the_grand_canonical_distribution(ideal_system):
    """Without interactions the region must hold Poisson(exp(B)) molecules.

    The run starts from an empty system, which also exercises a thermostat
    without any degree of freedom and pair lists that start empty.
    """
    workdir = ideal_system["dir"]
    log = _run_qdyn(
        workdir,
        _ideal_input(steps=40000, adams=math.log(3.0), pool=ideal_system["nwat"]),
        name="open",
    )
    assert re.search(r"Interacting waters\s+=\s+0\b", log)
    rows = _gcmc_log(workdir / "gcmc.log")
    _poisson_checks([row["n_region"] for row in rows[200:]], 3.0)
    assert all(row["n_region"] == row["n_on"] for row in rows)

    # inserted molecules carry the bath temperature in their six rigid-body
    # degrees of freedom, and none of them is taken for a hot atom
    assert "hot atom" not in log
    waters = {row["step"]: row["n_on"] for row in rows}
    kinetic = molecules = 0.0
    for step, t_free in re.findall(r"Temperature at step\s+(\d+):\s+T_tot=\s*\S+\s+T_free=\s*(\S+)", log):
        kinetic += float(t_free) * waters[int(step)]
        molecules += waters[int(step)]
    assert kinetic / molecules == pytest.approx(298.0, abs=6.0)


def test_ideal_gas_in_a_closed_region_started_empty(ideal_system):
    workdir = ideal_system["dir"]
    log = _run_qdyn(
        workdir,
        _ideal_input(
            steps=40000,
            adams=math.log(2.0),
            pool=30,
            more="mode                      closed\nempty_start               on",
        ),
        name="closed",
    )
    # the solvent molecules that qprep put inside the region are switched off as well
    assert re.search(rf"Ghost waters in the pool\s+=\s+{ideal_system['nwat']}\b", log)
    rows = _gcmc_log(workdir / "gcmc.log")[200:]
    _poisson_checks([row["n_owned"] for row in rows], 2.0)


def test_empty_ghost_pool_stops_the_run(ideal_system):
    workdir = ideal_system["dir"]
    log = _run_qdyn(
        workdir,
        _ideal_input(steps=2000, adams=math.log(500.0), pool=ideal_system["nwat"]),
        name="exhaust",
        ok=False,
    )
    assert "the ghost water pool is used up" in log


# -----------------------------------------------------------------------------
# closed mode
# -----------------------------------------------------------------------------


def test_closed_region_keeps_its_waters_in_and_the_others_out(water_system, tmp_path):
    workdir = _pooled_run_dir(water_system, tmp_path)
    log = _run_qdyn(
        workdir,
        _water_input(
            steps=600,
            gcmc=_gcmc_block(0.0, moves=0, more="mode                      closed"),
            energy=0,
        ),
    )
    owned_at_start = int(re.search(r"Waters owned by the region\s+=\s+(\d+)", log).group(1))
    assert owned_at_start > 10

    record = _gcmc_record(workdir / "final.re")
    assert record["mode"] == 2
    states = record["states"]
    assert states.count(1) == owned_at_start
    nat_solute = _read_topology(workdir / "cwt_water.top")["nat_solute"]
    x = _restart_coordinates(workdir / "final.re")
    owned, bulk = [], []
    for water, state in enumerate(states):
        first = 3 * (nat_solute + 3 * water)
        radius = math.sqrt(sum(c * c for c in x[first : first + 3]))
        if state == 1:
            owned.append(radius)
        elif state == 2:
            bulk.append(radius)
    # the wall is half-harmonic with 20 kcal/mol/A**2: thermal penetration is about 0.2 A
    assert max(owned) < REGION_RADIUS + 1.0
    assert min(bulk) > REGION_RADIUS - 1.0


# -----------------------------------------------------------------------------
# restart files
# -----------------------------------------------------------------------------


def test_restart_carries_the_water_states(water_system, tmp_path):
    workdir = _pooled_run_dir(water_system, tmp_path)
    first = _run_qdyn(
        workdir,
        _water_input(steps=100, final="first.re", gcmc=_gcmc_block(-35.0), energy=0),
        name="first",
    )
    rows = _gcmc_log(workdir / "gcmc.log")
    deleted = rows[-1]["del_acc"]
    assert deleted >= 3
    states = _gcmc_record(workdir / "first.re")["states"]
    assert states.count(0) == POOL + deleted

    # continue without moves: same waters, same energy, no pool key needed
    second = _run_qdyn(
        workdir,
        _water_input(
            steps=50,
            restart="first.re",
            final="second.re",
            gcmc=_gcmc_block(0.0, moves=0, pool=None),
            energy=0,
        ),
        name="second",
    )
    assert "Loaded GCMC water states from the restart file." in second
    assert re.search(rf"Ghost waters in the pool\s+=\s+{POOL + deleted}\b", second)
    assert _potential_by_step(second)[0] == pytest.approx(_final_potential(first), abs=0.011)
    assert _gcmc_record(workdir / "second.re")["states"] == states

    # with moves and no seed the random stream goes on where it stopped
    third = _run_qdyn(
        workdir,
        _water_input(
            steps=50,
            restart="first.re",
            final="third.re",
            gcmc=_gcmc_block(-35.0, pool=None, seed=None),
            energy=0,
        ),
        name="third",
    )
    assert "The GCMC random stream continues from the restart file." in third

    # a closed region takes over the waters that are inside it
    fourth = _run_qdyn(
        workdir,
        _water_input(
            steps=25,
            restart="first.re",
            final="fourth.re",
            gcmc=_gcmc_block(0.0, moves=0, pool=None, more="mode                      closed"),
            energy=0,
        ),
        name="fourth",
    )
    owned = int(re.search(r"Waters owned by the region\s+=\s+(\d+)", fourth).group(1))
    assert owned == int(re.search(r"Eligible waters in the region\s+=\s+(\d+)", fourth).group(1))
    assert _gcmc_record(workdir / "fourth.re")["states"].count(1) == owned


def test_restart_with_ghosts_needs_a_gcmc_section(water_system, tmp_path):
    """Without [gcmc] the ghosts would be switched on where they are parked."""
    workdir = _pooled_run_dir(water_system, tmp_path)
    _run_qdyn(
        workdir,
        _water_input(steps=25, final="first.re", gcmc=_gcmc_block(0.0, moves=0), energy=0),
        name="first",
    )
    log = _run_qdyn(workdir, _water_input(steps=25, restart="first.re", energy=0), name="plain", ok=False)
    assert "the restart file holds GCMC ghost waters" in log


# -----------------------------------------------------------------------------
# input checks
# -----------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        (
            {"gcmc": _replace_key(_gcmc_block(0.0), "radius")},
            "radius not specified (section gcmc)",
        ),
        (
            {"gcmc": _replace_key(_gcmc_block(0.0), "adams")},
            "give adams, or both mu_excess and bulk_density",
        ),
        (
            {"gcmc": _replace_key(_gcmc_block(0.0), "interval", "interval 30")},
            "interval must be a multiple of the non_bond list interval",
        ),
        (
            {"gcmc": _gcmc_block(0.0), "md": "shake_solvent             on"},
            "GCMC needs rigid water under SETTLE",
        ),
        (
            {"gcmc": _replace_key(_gcmc_block(0.0), "radius", "radius 11.9", "center 3.0 0.0 0.0")},
            "the GCMC region must lie inside the water sphere",
        ),
        (
            {"gcmc": _gcmc_block(0.0, pool=100000)},
            "pool is larger than the number of waters in the topology",
        ),
        (
            {"gcmc": _gcmc_block(0.0, pool=5)},
            "two interacting waters share their coordinates",
        ),
        (
            {"gcmc": _gcmc_block(0.0), "extra": "\n[sequence_restraints]\n1 100 5.0 0 0"},
            "GCMC cannot be combined with sequence restraints on solvent atoms",
        ),
    ],
    ids=[
        "no-radius",
        "no-adams",
        "interval",
        "legacy-shake",
        "region-outside",
        "pool-too-large",
        "pool-too-small",
        "solvent-restraint",
    ],
)
def test_input_that_gcmc_cannot_use_is_refused(water_system, tmp_path, changes, message):
    workdir = tmp_path / "run"
    workdir.mkdir()
    for name in ("cwt_water.top", "cwt.fep"):
        shutil.copy(water_system["pooled"] / name, workdir / name)
    md = "random_seed               4711\ninitial_temperature       298"
    if "md" in changes:
        md += "\n" + changes["md"]
    text = _water_input(
        steps=25,
        restart=None,
        md=md,
        gcmc=changes["gcmc"],
        extra=changes.get("extra", ""),
        energy=0,
    )
    log = _run_qdyn(workdir, text, ok=False)
    assert message in log


@pytest.mark.skipif(
    QDYNP is None or not QDYNP.is_file() or shutil.which("mpirun") is None,
    reason="set QDYNP to an MPI build of qdyn and have mpirun on the PATH",
)
def test_gcmc_refuses_to_run_under_mpi(water_system, tmp_path):
    workdir = _pooled_run_dir(water_system, tmp_path)
    (workdir / "md.inp").write_text(_water_input(steps=25, gcmc=_gcmc_block(0.0, moves=0), energy=0))
    result = subprocess.run(
        ["mpirun", "-np", "2", str(QDYNP), "md.inp"],
        cwd=workdir,
        text=True,
        capture_output=True,
        timeout=300,
    )
    assert "GCMC must run serially" in result.stdout + result.stderr
