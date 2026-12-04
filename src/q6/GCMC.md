# Grand canonical Monte Carlo of water in qdyn

qdyn can insert and delete water molecules in a spherical region of a
simulation sphere while the dynamics runs (GCMC/MD). The moves follow the Adams
formulation used by the Essex group in ProtoMS and grand. This file is the
reference for the engine side: how to prepare a topology, the input keys, the
output, and what has and has not been validated.

Status: first version. It runs in serial qdyn only, every trial move costs one
pair-list build and one full energy evaluation, and the chemical potential for
Q's spherical boundary still has to be calibrated (see "Reference state").

## How it works

With N waters in the region, a move that changes the potential energy by ΔU is
accepted with probability

    insertion   min[1, exp(B) / (N + 1) * exp(-ΔU / kT)]
    deletion    min[1, N * exp(-B) * exp(-ΔU / kT)]

where B is the Adams parameter. ΔU is the change of the full potential energy
of the step: non-bonded terms with LRF, Q-atom energies at the current λ, and
the boundary restraints.

Water molecules are never created or destroyed. The topology carries a pool of
ghost waters. A ghost has no interactions, sits at rest on its topology
coordinates, is not constrained by SETTLE and is not counted in any
temperature. An insertion switches a ghost on at a random position and
orientation in the region and gives it Maxwell-Boltzmann velocities; a deletion
switches a water of the region off. A system with a ghost pool and no moves
follows the system without the pool exactly.

The simulation volume is constant, so this is the μVT ensemble. Nothing in the
algorithm needs a barostat. What does depend on the boundary is the value of B
that corresponds to bulk water (next section).

Two region modes exist.

- `open`: waters diffuse through the region boundary, and any water inside can
  be deleted. This is only meaningful at the B of bulk water, and it is the mode
  for keeping a binding site hydrated during FEP.
- `closed`: the waters owned by the region are kept inside by a half-harmonic
  wall on the oxygen, and all other waters are kept out by the same wall. B can
  then take any value, which is what a titration of the site needs.

## Reference state

    B = mu_excess / kT + ln(V * bulk_density)

V is the volume of the region. `mu_excess` and `bulk_density` describe bulk
water. The published values (for TIP3P in grand: -6.09 kcal/mol and
1/30.345 Å⁻³) come from periodic boxes at 1 atm. A Q sphere has its own
radial and polarisation restraints, and its interior density need not be the
same, so both numbers have to be measured for the sphere set-up in use before
results are trusted. An error of 0.1 kcal/mol in `mu_excess` is about 1% in
density and shifts every titrated water by 0.1 kcal/mol.

The calibration is not part of this version, but the engine has what it needs.
For one sphere set-up (water model, radius, boundary settings):

1. Density. Prepare a pure water sphere with a pool and run plain MD with
   `moves 0` and a central region. The mean of `n_region` in the GCMC log,
   divided by the region volume, is `bulk_density`.
2. Excess chemical potential. This is the hydration free energy of one water
   molecule in the same sphere, which a standard Q FEP that decouples a water
   at the centre gives.
3. Check. GCMC in the central region at the resulting B has to leave the mean
   water count where plain MD has it. `adams_shift` moves B around that value
   without changing the other keys.

## Preparing a topology

Add the pool in qprep, after `solvate` and before `maketop`:

    boundary 1 0.0 0.0 0.0 25.0
    solvate 0.0 0.0 0.0 25.0 1 HOH
    gcmcpool 50
    maketop mysystem
    writetop mysystem.top

`gcmcpool n` appends n ghost molecules as the last solvent molecules of the
topology. They are copies of the solvent molecule closest to the solvent
centre, and they are left out of the effective solvent radius, so the sphere is
the same with and without a pool. The pool cannot be enlarged later without a
new topology and new restart files: make it comfortably larger than the number
of waters the region can gain. A run stops with an error when an insertion
finds the pool empty. qprep does not know the pool of a topology that it reads
back with `readtop`, so build a pooled topology from the PDB file rather than
from another topology.

Every stage that uses this topology needs a `[gcmc]` section, including
minimisation and equilibration, because without it the ghosts would be
ordinary waters stacked on one position. Use `moves 0` for stages that should
not sample.

## Input

Section `[gcmc]` switches GCMC on.

| Key | Default | Meaning |
| --- | --- | --- |
| `adams` | | Adams parameter B. Either this, or the next two keys |
| `mu_excess` | | excess chemical potential of bulk water, kcal/mol |
| `bulk_density` | | number density of bulk water, molecules/Å³ |
| `adams_shift` | 0 | added to B |
| `center` | solvent centre | region centre, `x y z` |
| `radius` | required | region radius, Å |
| `mode` | `open` | `open` or `closed` |
| `wall_force` | 20 | force constant of the closed-mode wall, kcal/mol/Å² |
| `pool` | 0 | number of ghost waters at the end of the topology (the number given to `gcmcpool`) |
| `interval` | required | steps between batches of moves; a multiple of `non_bond` |
| `moves` | 20 | trial moves per batch; 0 keeps the water count fixed |
| `seed` | 1 | seed of the GCMC random stream |
| `empty_start` | off | closed mode: switch the waters inside the region off at the start |
| `overlap_cutoff` | 0 (off) | reject insertions to, and deletions from, an oxygen position closer than this to a heavy non-Q atom without an energy evaluation |
| `accept` | `on` | `off` evaluates and logs every trial move but accepts none; the dynamics is then that of `moves 0`. For measuring trial energies (see `gcmc_trials`) |
| `trial_energy` | `full` | how a trial move is evaluated: `full` rebuilds all pair lists and evaluates the whole system; `fast` evaluates only the moved water (see below); `check` does both, lets the full energy decide and reports the largest difference in the summary. `fast` and `check` need fixed lambdas |

Section `[files]` takes three optional keys: `gcmc` (log file, default
`gcmc.log`), `gcmc_states` (water states per trajectory frame, not written
by default) and `gcmc_trials` (one line per trial move: step, move type,
waters in the region before the move, oxygen distance from the region centre,
energy change and whether it was accepted; not written by default).

With `accept off` the insertion energies are Widom test-particle energies and
the deletion energies their reverse, both in the unperturbed system. Bennett's
acceptance ratio on the two sets gives the excess chemical potential for the
Hamiltonian that GCMC uses.

Example for a hydrated binding site during FEP:

    [gcmc]
    mu_excess      -6.09
    bulk_density   0.032954
    radius         8.0
    center         12.3 4.5 -7.8
    pool           50
    interval       100
    moves          20

## Output

The GCMC log has one line per batch with the state after the batch: step,
eligible waters in the region, interacting waters, waters owned by a closed
region, cumulative attempts and acceptances, and the potential energy. The
water count per batch is all that a titration analysis or reweighting between
B values needs.

The states file has one line per trajectory frame with one digit per water:
0 ghost, 1 owned by a closed region, 2 ordinary solvent, 3 excluded by the
topology. Ghost waters stay in the trajectory at their topology coordinates;
use the states to hide them.

The final energy summary is followed by a GCMC summary with the totals.

## Restart files

qdyn appends the water states and the state of the GCMC random stream to the
restart file. A continuation reads them, and then ignores `pool`. Without a
`seed` key the random stream continues where it stopped.

- A restart file that holds ghosts cannot be continued without a `[gcmc]`
  section; qdyn stops with an error.
- Continuing an open-mode run in closed mode gives the region the waters that
  are inside it at the start. Continuing a closed-mode run in closed mode keeps
  the ownership, so keep the region the same.
- A restart file without the record (plain MD) is treated like a fresh start:
  the last `pool` waters are switched off, with a warning.

## Limits of this version

- Spherical boundary only, and serial qdyn only. qdynp stops with an error.
- Rigid three-site water under SETTLE. The legacy `shake_*` keys select SHAKE,
  so use `constrain_solvent` (or give `constraint_algorithm`).
- No sequence, atom, distance, angle or wall restraints on solvent atoms.
- Not together with `[lambda_scaling]` (NEQ).
- The region has to lie inside the water sphere. A region that reaches the
  outer 3 Å gets a warning, because the polarisation restraints act there.

## Cost and sampling

With `trial_energy full` a trial move builds the pair lists and evaluates the
energy of the whole system. For a 15 Å sphere of 461 TIP3P waters one trial
costs as much as 11 MD steps (16 ms against 1.5 ms on one core; 25 ms against
3 ms on a Hábrók node with AMBER14sb TIP3P).

`trial_energy fast` evaluates only what the moved water changes. The energy is
split as U = NB + L, where NB is the pair terms (solute-solute, solute-water,
water-water and the Q-atom pairs) and L everything else (bonded terms,
restraints including the radial and polarisation restraints of the sphere, and
the LRF energy). A trial then costs:

- the pair lists of the moved water alone, with the cut-off rules of the full
  builders (water-water by oxygen distance; solute-water by switch atom or by
  any atom of the charge group, as the topology says; Q-atom-water by distance
  from the sphere centre), and its pair energy E_pair from the same kernels;
- with LRF, the exchange of fields between the moved water and every charge
  group beyond the cut-off: the water is added to (insertion) or taken out of
  (deletion) their Taylor expansions, and on insertion its own expansion is
  built;
- L of the new state, from pot_energy without the pair kernels.

U_new = (U_cur - L_cur) ± E_pair + L_new. After a rejection the LRF fields
are restored from a copy; after an acceptance the lists and the energy are
rebuilt in full. With the same seed, `fast` and `full` give the same run (the
test suite checks the batch log, energies, coordinates and velocities bit for
bit); in the 15 Å sphere the two trial energies agree to 1e-8 kcal/mol. A trial
then costs 0.19 ms instead of about 25 ms, so the moves cost less than the MD.

In bulk water about 4 of 10,000 trial moves were accepted, as expected for
instantaneous insertions and deletions in a dense liquid; an empty hydration
site should accept insertions far more readily. `overlap_cutoff 2.0` skipped
the energy evaluation for most insertion attempts and cut the cost of full
trials by 42%. It keeps the moves reversible, but it is off by default and has
only been checked for consistent bookkeeping.

## Validation

`test/q6/test_gcmc.py` builds its systems with qprep and checks:

- a system with a ghost pool reproduces the system without one: energy
  summaries with the Q-atom energies, temperatures, coordinates and velocities
  (with gfortran the two runs agree bit for bit, the energy file included);
- the energy that GCMC keeps after each batch equals the energy of the MD step,
  except on the steps where the polarisation restraint updates its average;
- a solvent without interactions follows the Poisson distribution with mean
  exp(B) in the region, in open mode and in a closed region started empty, and
  inserted molecules have the bath temperature;
- the closed-mode wall, restart files, and the checks on the input.

Runs without a `[gcmc]` section give output identical to the code before this
feature.

A first look at bulk water, too short to be a calibration: 30 ps of GCMC in an
8 Å region of a 15 Å TIP3P sphere (30,000 trial moves per run), with B from the
periodic-box values above and shifted by 3 either way.

| B | Insertions accepted | Deletions accepted | Net change in waters |
| --- | --- | --- | --- |
| -9.03 | 2 | 19 | -17 |
| -6.03 | 5 | 7 | -2 |
| -3.03 | 12 | 1 | +11 |

Plain MD of the same sphere held 70.1 waters in that region (0.0327 Å⁻³),
against 70.7 for the periodic-box density.

Not yet done: the calibration of the reference state, a check that open and
closed mode give the same occupancy, a titration against double decoupling,
and FEP benchmarks.
