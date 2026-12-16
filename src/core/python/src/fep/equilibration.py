"""Heating and relaxation of one end state before the windows are made."""
import os
import time
from dataclasses import dataclass, replace
from pathlib import Path

from fep.log import log
from fep.parser import q_atoms
from qgpu.restraints import SeqRestraint


@dataclass(frozen=True)
class Stage:
    steps: int
    stepsize: float          # fs
    temperature: float       # K
    bath_coupling: float
    constrain_hydrogens: bool
    constrain_solute: bool
    k_ligand: float          # restraint on the ligand atoms
    to_center: int           # 1: restrain the ligand's centre instead of each atom
    k_pair: float            # restraints between the two ligand copies


def heating(temperature):
    """
    Heating and relaxation in five stages, as eq1-eq5 of QligFEP
    Updates: Always set constrain_solute false
    """
    return (
        Stage(10000, 0.1, 1, 0.2, False, False, 10.0, 0, 1.5),
        Stage(5000, 2.0, 50, 2.0, True, False, 10.0, 0, 1.5),
        Stage(5000, 2.0, 150, 2.0, True, False, 5.0, 0, 1.5),
        Stage(5000, 2.0, 275, 2.0, True, False, 2.5, 0, 1.5),
        Stage(50000, 2.0, temperature, 10.0, True, False, 1.0, 1, 0.5),
    )


def _contiguous_ranges(atoms):
    """Collapse 1-based atom indices into sorted inclusive (ai, aj) spans."""
    ordered = sorted(set(atoms))
    if not ordered:
        return []
    ranges = []
    start = end = ordered[0]
    for atom in ordered[1:]:
        if atom == end + 1:
            end = atom
        else:
            ranges.append((start, end))
            start = end = atom
    ranges.append((start, end))
    return ranges


def _is_ligand_restraint(restraint, q_set):
    """Whether `restraint` already covers the ligand Q atoms (as in a water leg)."""
    covered = {a for a in q_set if restraint.ai <= a <= restraint.aj}
    if not covered:
        return False
    # A single-atom positional restraint (e.g. a pinned counter-water oxygen with to_center=0)
    # on a multi-atom Q region is not a whole-ligand restraint.
    return len(covered) > 1 or covered == q_set or restraint.to_center != 0


def _heating_seq_restraints(config_restraints, fep_file):
    """Build a per-stage sequence-restraint selector for heating.

    Without `fep_file`, preserves the legacy behaviour of rescaling every restraint in
    `config_restraints`. With `fep_file`:
    - pre-existing ligand restraints (water leg) keep the exact existing schedule across all 5
      stages (stages 1-4: k=10,10,5,2.5, to_center=0; stage 5: k=1.0, to_center=1);
    - pre-existing non-ligand restraints (e.g. a pinned counter-water CWT) are preserved
      unchanged across all 5 stages;
    - if no pre-existing ligand restraint is present (protein leg, where md_0500_0500.inp
      omits ligand sequence_restraints), uncovered Q atoms are restrained with
      SeqRestraint(ai, aj, k=stage.k_ligand, ih=False, to_center=0) during stages 1-4
      (stage.to_center == 0) and released in stage 5 (stage.to_center == 1), matching
      classic QligFEP eq1-eq5.
    """
    existing = tuple(config_restraints)
    if fep_file is None:
        return lambda stage: [
            replace(r, k=stage.k_ligand, to_center=stage.to_center) for r in existing
        ]

    q_set = {a + 1 for a in q_atoms(fep_file)}
    ligand_existing = []
    other_existing = []
    covered_q = set()
    for r in existing:
        if _is_ligand_restraint(r, q_set):
            ligand_existing.append(r)
        else:
            other_existing.append(r)
        covered_q.update(a for a in q_set if r.ai <= a <= r.aj)

    synthesized_ranges = [] if ligand_existing else _contiguous_ranges(q_set - covered_q)

    def for_stage(stage):
        restraints = [
            replace(r, k=stage.k_ligand, to_center=stage.to_center) for r in ligand_existing
        ]
        restraints.extend(other_existing)
        if stage.to_center == 0:
            restraints.extend(
                SeqRestraint(ai=ai, aj=aj, k=stage.k_ligand, ih=False, to_center=0)
                for ai, aj in synthesized_ranges
            )
        return restraints

    return for_stage


def _format_seq_restraints(restraints):
    if not restraints:
        return "none"
    return ", ".join(
        f"{r.ai}-{r.aj} (k={r.k:g}, ih={int(r.ih)}, to_center={r.to_center})"
        for r in restraints
    )


def equilibrate(engine, config, lambdas, restart, fep_file=None):
    """Heat and relax the system at `lambdas`; returns the final state.

    The final state is also written to the Q restart file `restart`. If that file is already
    there, it is loaded and nothing is run. Otherwise the run starts from the engine's current
    state. `config` is the template: its restraints give the atoms, the stages give the strengths.
    When `fep_file` is given and `config.seq_restraints` does not already restrain the ligand
    (e.g. a protein leg), ligand Q atoms from `fep_file` are restrained during heating stages
    1-4 (`to_center == 0`) and released in stage 5 (`to_center == 1`).
    """
    restart = Path(restart)
    if restart.exists():
        log.info("end state lambdas %s: loaded from %s, no heating", lambdas, restart)
        engine.load_restart(restart)
        return engine.get_state()
    # The engine also writes the file during the run: use another name until the run is over,
    # so that a killed job leaves no file that looks finished.
    unfinished = restart.with_name(restart.name + ".unfinished")
    stages = heating(config.temperature)
    seq_for_stage = _heating_seq_restraints(config.seq_restraints, fep_file)
    started = time.time()
    for number, stage in enumerate(stages, 1):
        stage_seq = seq_for_stage(stage)
        log.info("end state lambdas %s: heating stage %d of %d, %d steps of %g fs at %g K, "
                 "seq_restraints: %s",
                 lambdas, number, len(stages), stage.steps, stage.stepsize, stage.temperature,
                 _format_seq_restraints(stage_seq))
        engine.update_config(
            steps=stage.steps, stepsize=stage.stepsize, temperature=stage.temperature,
            # always Berendsen: these stages quench the starting structure with a very short coupling time
            thermostat="berendsen", bath_coupling=stage.bath_coupling,
            constrain_hydrogens=stage.constrain_hydrogens,
            constrain_solute=stage.constrain_solute, lambdas=lambdas,
            seq_restraints=stage_seq,
            dist_restraints=[replace(r, k=stage.k_pair) for r in config.dist_restraints],
            final_file=str(unfinished) if stage is stages[-1] else "")
        result = engine.run()
        log.info("    done: potential energy %.1f kcal/mol", result.final_upot)
    engine.update_config(final_file="")
    os.replace(unfinished, restart)
    log.info("end state lambdas %s: heated in %.0f s, written to %s", lambdas, time.time() - started, restart)
    return engine.get_state()
