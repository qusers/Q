# QresFEP-X topology model (first cut)

Package: `src/QligFEP/alchemy/` — independent of `qresfep.py`, consumed by a future
`HybridTopologyBuilder`.

```
ChemicalState (endpoint Hamiltonian, term by term)  x2
        + AtomMapping (which atom corresponds to which; policy-specific)
        -> AlchemicalTopologyDiff (COMMON / A_ONLY / B_ONLY / A_B_PARAMETER_CHANGE
           for atoms, bonds, angles, torsions, impropers, exclusion/1-4 relations)
           + hybrid artifacts (cross-branch angles/torsions, A-only x B-only pairs)
           + branch anchors, core-bond changes, stereo labels not encoded by any term
           + suggested benchmark topology class (T1-T5) with reasons
```

* `QForceField` reads Q `.lib`/`.prm` (types, charges, bonds, impropers, connections;
  vdW, bond, angle, Fourier torsion series with `?` wildcards, impropers). Nothing in the
  model depends on OPLS or OpenFF; an OpenFF-derived residue only has to produce the same
  per-atom (type, charge) and per-term parameters.
* `ChemicalState.from_q_residue` embeds the site between full Ala flanks (`-X`, `+X`), so
  phi/psi/omega terms and the neighbours' impropers that touch the site are included.
  Only terms with at least one site atom are kept. The CA stereo label (`L`/`D`) is
  metadata the force field may not encode.
* Mapping policies are separate constructors: `qresfep_dual_topology` (QresFEP-2: share
  N/H/CA/HA/C/O, HA not shared with Gly), `maximal_by_name`, `by_names`. Validation
  refuses non-injective mappings, unmapped context atoms and (by default) element changes.

## What the design cases show (OPLS-AA/M)

| Case | Class | Key findings |
|---|---|---|
| Leu→Ala (dual topology) | T1 | Both branches hang from CA only. Hybrid adds 1 cross-branch angle (CB–CA–cb) and 6 cross-branch torsions; QresFEP's FEP files remove the angle and all 6 torsions (`chi1_atoms` includes the CB hydrogens); the endpoint-energy harness confirms this in the engine. |
| Asn→Gly, Gly→Ala | T3 | CA is a mapped atom with A/B parameters (C224, 0.14 ↔ C223, 0.08). QresFEP's 4 zeroed angles are exactly the cross-branch angles. Retyping Gly CA as C224 (what the QresFEP hybrid does) changes **no** bonded or vdW parameter in OPLS-AA/M, so it is harmless for this force field (not in general). |
| Ala→Pro | T4 | The Pro ring is a B-only branch anchored at **two** common atoms (CA and N): ring closure onto the core. N and CA change type and charge, psi torsion parameters change, and the amide-H improper is replaced by the CD improper. The hybrid couples H (A-only) to the ring (11 cross-branch torsions). Current QresFEP refuses Pro, correctly. |
| L-Ala→D-Ala (full mapping) | T2 | Every term is COMMON: OPLS-AA/M has no term that distinguishes L from D. A complete mapping therefore gives a zero Hamiltonian change; the stereo change has to come from a different mapping (unmapping the CA substituents), an endpoint-specific chiral restraint/improper with its analytic correction, or both. The diff flags this as "NOT encoded". |

The full sweep (all 21x20 canonical non-Pro pairs under the QresFEP policy) gives T1 for
side-chain replacements and T3 exactly when Gly is involved, with no core-bond change and
every branch anchored at CA; every Pro mutation gives T4. That matches the benchmark
harness strata (`sidechain` / `gly` / `pro`).

## Open design questions

1. *(Resolved.)* Cross-branch torsions in canonical QresFEP: all of them are already
   removed, hydrogen-containing ones included (an earlier draft of this note said
   otherwise). The `qresfep` policy now follows `chi1_atoms` and equals `all` for every
   canonical non-Pro pair.
2. L/D representation: unmapped CA substituents (dual branch) versus mapped atoms with
   an endpoint-specific chiral improper/restraint. Needs a force-field-independent
   stereo descriptor (signed volume from coordinates) instead of a label.
3. Pro: a two-anchor branch means the hybrid ring is constrained by both endpoints'
   geometry. Needs explicit handling of the H/ring cross terms and of the N/CA
   parameter change. This is the next builder target.
4. Context: Ala flanks are a default. Pro or Gly neighbours change which terms touch
   the site (e.g. a Pro at i+1 has no amide H), so real sites should be built from the
   actual sequence.

## Hybrid self-checks (`alchemy/hybrid.py`)

`HybridTopology.from_diff` builds the union (dual) graph and checks, per endpoint, whether
the hybrid reproduces that endpoint's Hamiltonian term by term, given that Q takes bonded
parameters from the fixed topology types unless the FEP file switches them:

* missing terms / parameter mismatches / extra terms among real atoms;
* which mismatches the FEP file would have to switch (`[change_bonds]` etc.);
* each dummy group's junction (terminal / dual / ...) and the bonded terms that couple
  it to two or more real atoms. Whether those factorize should be checked against the
  dummy-atom rules of Fleck, Wieder & Boresch (JCTC 2021) before a builder relies on them.

`common_type="auto"` picks, per mapped atom whose type changes, the endpoint type that
minimizes the number of switched terms.

Results with OPLS-AA/M and QresFEP's cross-branch policy:

| Set | Endpoints exact without switching | Dummy junctions |
|---|---|---|
| 420 canonical non-Pro pairs | 420/420 (auto typing gives the non-Gly CA type, i.e. QresFEP's rule; Gly CA type C223 would break Gly->X because OPLS-AA/M has no C223-C135 terms) | all terminal (anchored at CA) |
| 42 Pro pairs | 0/42; 11-26 bonded terms need A/B switching (N/CA typed as Pro: N239/C246) | the ghost Pro ring at the non-Pro end is a **dual** junction (CA and N) |

So the first builder target for T4 is concrete: emit FEP bonded switching for the
`switched_terms`, and treat the dual-junction ghost ring (remove/soften the ring terms
that constrain the real N-CA geometry at the non-Pro endpoint, with the correction
accounted for) — then validate with the endpoint-energy harness.
