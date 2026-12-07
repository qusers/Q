# Noncanonical-residue endpoint parameterisation (QresFEP-X prototype)

Module: `src/QligFEP/ncaa_params.py`. Tests: `test/qligfep/test_ncaa_params.py`.
Reference output for the test residues: `src/QligFEP/FF/ncaa/{opls,openff}/`.

## What it does

```bash
python -m QligFEP.ncaa_params NLE 'N[C@@H](CCCC)C(=O)O' --description L-norleucine --out out/
python -m QligFEP.ncaa_params --test-set --out src/QligFEP/FF/ncaa      # NLE, ABA, PFF, DAL x both modes
```

1. **Capped model.** The input is the free amino acid (neutral or zwitterionic) or the capped
   `ACE-X-NME` SMILES. The free acid is capped by a reaction that keeps the CA stereo. All
   parameters come from this chemically explicit endpoint, not from a side-chain fragment.
2. **Naming.** Backbone atoms are `N H CA HA C O`, and the side chain gets PDB Greek names
   (CB, CG1, CD2, HD11, ...) on a BFS from CA. Overrides are allowed, e.g. `FH→F` for 4-F-Phe
   to match the CCD name. Library atom order follows the canonical OPLS entries:
   N H CA HA, then side chain, then C O.
3. **Conformer.** RDKit ETKDGv3 with a fixed seed, then MMFF94 relaxation. The coordinates go
   into the provenance record.
4. **Charges.** These are computed on the whole capped molecule. The default `auto` uses the
   force field's own charge model. Sage 2.3.0 (`openff-2.3.0.offxml`, also the QligFEP ligand
   default) names a NAGL model, `openff-gnn-am1bcc-1.0.0.pt`. `--charges am1bcc` runs AmberTools
   sqm on the recorded conformer instead.
5. **Parameters.** `ForceField.label_molecules` is run on the capped molecule. Every atom of X
   with OpenFF parameters gets its own Q type, `<RES><atom>` (≤ 8 chars, Q's `keylength`), so
   the fragment can never collide with or override OPLS types.
6. **Output per residue:** `RES.lib` (one Q library entry: `head N`, `tail C`, impropers,
   charge groups), `RES.prm` (a fragment of `[atom_types] [bonds] [angles] [torsions]
   [impropers]` to append section-wise to `OPLSAAM.prm`; `merge_prm()` does this),
   `RES.provenance.json`, `RES.endpoint.json` (see below) and `RES_capped.pdb`.

How the units are converted, checked against `src/q6`:

| Term | OpenFF | Q | Conversion |
|---|---|---|---|
| bond, angle | `½k(x−x0)²` | `0.5*fk*dx²` | K = k |
| proper torsion | `k/idivf (1+cos(nφ−δ))` | `fk*paths⁻¹*(1+cos(rmult φ − δ))` | one line per Fourier term, `paths = idivf`, periodicity kept positive (Q's `torcode` adds up every exact-match line) |
| improper | one trefoil, applied to 3 permutations at `k/3` (`idivf=auto`) | periodic `fk(1+cos(2φ−φ0))`, central atom 2nd, only those listed in the lib | all 3 permutations written to the lib, each with fk = k/3 |
| LJ | σ, ε, Lorentz–Berthelot, 1-4 × 0.5 | geometric A/B per type | A = √(4εσ¹²), B = √(4εσ⁶); 1-4: A/√2, B/√2 |

## The backbone decision

**Decided (2026-12-07):** `opls` is the default for QresFEP-X ncAA endpoints. `openff` is kept
as a check, to quantify how much the hybrid `opls` model matters, and for pure ncAA↔ncAA
endpoints. It is not used for production mutations from OPLS residues.

QresFEP runs with OPLS-AA/M. Every residue next to X, and every canonical endpoint X is mutated
from, is OPLS. Two backbone treatments are implemented (`--backbone`):

| | `opls` (default) | `openff` |
|---|---|---|
| N H CA HA C O types | OPLS (`N238 H241 C224 H140 C235 O236`; PRO's for N-substituted X) | OpenFF (`RESN`, `RESCA`, ...) |
| backbone charges | OPLS ALA values, exactly | OpenFF capped-model values (N ≈ −0.56, C ≈ +0.64, O ≈ −0.60, CA ≈ +0.05) |
| side chain | OpenFF types and charges, shifted uniformly to an integral residue (shift −0.035 … −0.044 e in total for the test set) | OpenFF; the caps' residual (+0.04 e) is spread over X |
| terms among backbone atoms only (φ, ψ, ω, peptide bond, backbone impropers) | OPLS, already in `OPLSAAM.prm` | OpenFF where the capped model contains every atom of the term; otherwise the OPLS term with X's backbone types swapped for their OPLS equivalents (the neighbours' ψ/φ, impropers centred on neighbour atoms) |
| terms that touch a side-chain atom (N–CA–CB, C–N–CA–CB, χ1, ...) | OpenFF | OpenFF |
| junctions to every host residue that has a head or tail (canonical, termini, ACE, NMA) | written with each neighbour's types (e.g. CB–CA–C–N239 for a following Pro) | same |
| **backbone in a mutation OPLS-WT → X** | **Hamiltonian-identical, so it stays COMMON**, as in canonical QresFEP | **not common**: backbone charges, LJ and bonded terms (including the neighbours' junction terms) must be perturbed |

**Why `opls` is the default.** QresFEP's dual-topology scheme shares the backbone and perturbs
only the side chains. That is valid only if the shared atoms are Hamiltonian-compatible. In
`opls` mode they are, by construction: the tests check that types and charges equal OPLS ALA.
The atom mapping then stays "backbone common, side chain dual", and the hybrid library writer
(`write_hybrid_lib`) can treat X like any canonical mutant.

**The price.** An `opls` residue is a hybrid model, not a Sage residue:

* The mixed torsions (C–N–CA–CB, N–CA–CB–CG, ...) are Sage terms. They sit next to OPLS-AA/M's
  φ/ψ terms, and the two sets were fitted against different partners. OPLS-AA/M fitted its
  φ/ψ/χ1 jointly. Without a QC re-fit, the X backbone/χ1 conformational energetics are neither
  OPLS-AA/M nor Sage.
* The side-chain charges are Sage/NAGL charges of the capped model, minus a uniform shift
  (≈ −0.003 e per atom) that absorbs the fact that Sage's CA/N/C charges differ from the OPLS
  ones. The shift is recorded. Sage spreads polarisation onto CA (+0.05) differently from
  OPLS's charge groups (CA +0.14, HA +0.06).

**`openff` mode** gives a self-consistent Sage residue (within Q's global settings, below). The
cost is a perturbed backbone in every mutation from an OPLS residue: about 0.06–0.14 e on each
backbone atom, plus new LJ and bonded terms. That pushes the perturbation into the neighbours'
junction terms and makes the shared-backbone assumption false. Use it to build pure
ncAA↔ncAA (both `openff`) endpoints, or to quantify how much the `opls` hybrid matters.

**Settings neither mode can make Sage-like.** Q has one value per system for each of these:

* vdW combination rule: OPLS-AA/M is geometric; Sage uses Lorentz–Berthelot. OpenFF σ/ε are
  converted to geometric A/B. Self-interactions are exact, but cross-interactions (X–X and
  X–protein) use geometric σ. The error is small for C/H, larger for very unlike pairs.
* 1-4 electrostatics: the host value 0.5 applies inside X (Sage uses 0.8333). LJ 1-4 is 0.5 in
  both.
* Both settings are recorded in every provenance file.

## Stereochemistry (D-alanine)

`DAL` (D-Ala) and an L-Ala built the same way give **identical** `.lib`/`.prm` apart from the
residue name. `test_d_and_l_alanine_share_parameters` checks this.

* Sage's SMIRKS are stereo-blind.
* NAGL is graph-based.
* With AM1-BCC the mirror-image ETKDG conformer gave identical charges here too. In general,
  AM1-BCC charges are conformer-dependent, not stereo-dependent.
* Q's library has no chirality-restraining improper on CA. OPLS has none either.

So chirality lives **only in the coordinates**. The provenance records `ca_handedness`
(computed from the conformer) and the CIP label. For an L→D mutation this means:

* A topology diff on these endpoints finds no parameter change at all.
* The whole transformation is the geometric swap of HA and CB around CA. That cannot be
  expressed by perturbing charges or types. It needs a dual topology for HA/CB (both sets
  present, each set's own angles), or a chirality restraint.
* The AtomMapping must therefore mark CB/HA as *not* mappable between L and D, even though the
  graphs are isomorphic. This is the "do not maximise the common core just because atoms are
  graph-isomorphic" rule, with a concrete example.

## How this feeds a generic topology-diff engine

`RES.endpoint.json` (`schema: qresfepx.endpoint_state/0.1`) is a residue-local
**ChemicalState**:

* `atoms[]`: name, element, Q type, charge (the one written to the lib), raw OpenFF charge,
  σ/ε (OPLS-typed atoms are back-converted from A/B), mass, and source (`openff:<smirks id>` or
  `host:OPLSAAM ALA N`).
* `bonds[]` by atom name.
* `terms[]`: every bonded term by residue-local atom names, using `-C`, `-CA`, `+N`, `+H`,
  `+CA` for neighbour atoms. Each term carries its type tuple, Q-unit parameters and source.
  Terms that `OPLSAAM.prm` resolves are listed with `source: host` and empty `params`. A
  consumer that needs numbers for them resolves them with `PrmTables` (`read_prm(...)
  .torsion(...)` etc., which follow Q's lookup rules, wildcards included).
* `param_units` spells out the energy expressions.

Given two endpoint states A (e.g. OPLS LEU, which can be generated from the host lib and prm
with the same `read_lib`/`read_prm` readers) and B (NLE), the engine:

1. builds an AtomMapping from names and graph, restricted to atoms whose (type, charge, LJ)
   agree. In `opls` mode that is N/H/CA/HA/C/O, and the backbone becomes COMMON automatically.
   In `openff` mode nothing qualifies, so the diff correctly reports a perturbed backbone.
2. diffs per-atom charge/type/LJ and per-term parameters, keyed by mapped atom names.
3. emits Q FEP sections: `[change_charges]`, `[atom_types]`/`[change_atoms]`, and
   `[change_bonds]`/`[angles]`/`[torsions]` for terms whose parameters differ. Terms that span
   the two side-chain topologies get zero force constants, as `find_missing_bonded` does today.

Nothing in the state is OpenFF-specific. An AMBER/GAFF, CHARMM/CGenFF or hand-fitted endpoint
fills the same fields, with `source` saying where each value came from.

## Validation done here

* `pytest test/qligfep/test_ncaa_params.py`: 111 tests pass. They check:
  * integral charge, using exact decimal arithmetic on the written lib
  * naming and connections, against expected PDB names
  * `opls` backbone identical to OPLS ALA; `openff` backbone differs
  * the lib parses with `QligFEP.IO.parse_lib`
  * the merged prm resolves every bond/angle/torsion/improper of ALA-X-PRO, GLY-X-GLY,
    PRO-X-SER and ACE-X-NMA (Python lookup with Q's rules)
  * no duplicated torsion lines
  * D/L identity, and the provenance keys
  * **qprep builds the topology with no missing parameters and total charge 0.00** for ACE-X-NMA
    and the three neighbour contexts above, for all 4 residues × 2 modes
  * the AM1-BCC route works
* Test environment: `env/qresfepx-openff` (Python 3.12, openff-toolkit 0.19.1, openff-forcefields
  2026.11.0, openff-nagl 0.6.1, nagl-models 2026.09.0, AmberTools 26, RDKit 2026.09). qprep is
  the binary built from `Q/src/q6`.

## Limitations / next steps

* **No dynamics or energy check yet.** Nothing has run MD, and nothing compares Q single-point
  energies with OpenFF/OpenMM on the capped model. That comparison is the next validation step.
  It will expose the combination-rule and 1-4 differences as a number.
* **No fitted terms.** Every term is transferred from Sage. The provenance has a
  `fitted_terms` list ready for QC torsion re-fits of the mixed backbone/χ1 torsions (the
  obvious weak spot of `opls` mode).
* **`openff` mode cannot chain two ncAAs.** Junctions are generated against host neighbours
  only, so adjacent `openff` residues miss X–X peptide terms. A test documents this. `opls`
  mode handles X–X.
* **Single conformer** for AM1-BCC (no ELF10 or multi-conformer averaging).
* **Scope of the residue chemistry:**
  * Assumed: neutral α-amino acids with a standard N–CA–C(=O) backbone.
  * Not tested: N-substituted (Pro-like) ncAAs, which use PRO's OPLS backbone in `opls` mode;
    charged side chains (net charge is taken from the formal charge); backbone-modified
    residues.
  * Not supported: covalent adducts.
  * The `opls` mode refuses Gly-like X, which has no side chain.
* **Charge groups:** `opls` uses OPLS-style N/H/CA/HA and C/O groups plus one side-chain group.
  `openff` uses one group for the whole residue. Fine for `switch_atoms on`; not tuned.
* **Not yet integrated:** QresFEP's mutation setup does not read these libraries yet. Hooking
  them in means passing extra lib/prm files to `write_hybrid_lib` and `write_merged_prm`, plus
  the AtomMapping work in the topology-model session.
