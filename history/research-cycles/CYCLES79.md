# Molten salts | Cycles 7–9

**Retain Study 38 as the research reference.** The new diagnostic combination reduced the historical maximum by 10.16 K and reduced RMS by 0.67 K. It exceeded the ten-choice limit, introduced extra liquidus turns and lost its peak advantage during withholding. All three cycles used the [existing protocol](PROTOCOL.md) and unchanged 391-row ledger, with no continuous liquid fitting, new simulations or reassignment of measurements.

[Comparison figure](cycle9/results/comparison.pdf) · [All main symbolic results](cycle9/results/screen.csv) · [Reproduction script](replay79.sh)

![Historical error versus held-out results and Rb-rich curvature](cycle9/results/comparison.png)

## Decision table

| Comparison | Point RMS K | Equal-system RMS K | Mean worst four systems K | Peak K | <10 K | >40 K | Fully passing systems |
|---|---:|---:|---:|---:|---:|---:|---:|
| Study 38 | 15.16 | 17.97 | 56.02 | 60.31 | 245 | 10 | 8/34 |
| SP implementation | 18.26 | 29.22 | 78.17 | 97.94 | 256 | 20 | 6/34 |
| Compact V12 search winner | 16.67 | 20.53 | 57.23 | 60.56 | 227 | 15 | 6/34 |
| Full diagnostic, 27 choices | 14.49 | 16.03 | 48.87 | 50.15 | 249 | 9 | 8/34 |
| Restricted diagnostic, 23 choices | 14.55 | 16.10 | 48.99 | 50.15 | 246 | 9 | 8/34 |

The tail metric averages the largest absolute residual from each of the four worst distinct systems. The full diagnostic is the guarded historical selection under the specified worst-first criterion. Other choices give slightly smaller point RMS. The restricted diagnostic excludes the NaF–KF substitution after curve inspection. These choice counts include inherited and structural decisions. They are not counts of fitted continuous parameters. [Paired predictions](cycle9/results/temperatures.csv) and [all score components](cycle9/results/scores.csv) include the changes of phase and the identities of the three worst chemistries.

## Cycle 7 · Reconstruct binary thermodynamics from curvature

The positive thermodynamic-factor form can improve one pair while damaging others. The two-node projection of the published assessment takes LiCl–CsCl from 19.25 to 14.00 K binary RMS, and NaF–KF from 8.79 to 5.45 K. LiF–RbF worsens from 28.03 to 36.47 K. At three large misses, integration over the Li-rich third alone accounts for roughly 1.2 kJ/mol difference in the Li chemical potential relative to the assessment. Two matching curvatures fail to preserve the needed integral. The assessment is historical evidence with data overlap.

[Plan](cycle7/PLAN.md) · [Equations and review](cycle7/REVIEW.md) · [Brainstorm before cycle 8](cycle7/BRAINSTORM.md)

## Cycle 8 · Conserve contacts shared by neighboring environments

A constrained statistical partition distinguishes minority ions sharing an edge from those on separate edges. At identical unconstrained statistical weight, the predicted 524 errors with four extra states on V12 are +69.70 K and +29.58 K. Independent shells achieve +6.38 K but develop negative curvature. Conserving shared edges removes part of the association response and often leaves instability elsewhere. At half density the separated shell retains positive curvature in the sample, with +42.99 K error. This local entropy model cannot repair the heat-capacity discrepancies. No assumed motif is established experimentally.

[Plan](cycle8/PLAN.md) · [Derivation and review](cycle8/REVIEW.md) · [Brainstorm before cycle 9](cycle8/BRAINSTORM.md)

## Cycle 9 · Select mechanisms and test their transfer

The main search tested 1,000 distinct assignments. Seven met the ten-choice limit. Another 176 compact assignments were tested on the smaller core. Neither compact pool displaced Study 38 in guarded system withholding.

The full diagnostic combines the LiCl–CsCl and NaF–KF curvature conversions with conditional blocking for NaF–KF–CsF and a separated half-density shell for NaF–KF–RbF. It moves the worst error to LiF–NaF–RbF. Selection on remaining systems gives a held-out maximum of 60.36 K, remaining sources 66.06 K, and remaining halides 76.35 K. Omitting the single NaF–KF–RbF observation removes the preference for the shell. The alternative K–Rb solid returns both the reference and the full diagnostic to 82.38 K peak error.

Resolved slope signs decline from 43/45 to 41/45, with two extra minima in the same NaF phase. Omitting the NaF–KF intervention recovers the two slopes. The restricted search still reaches 50.15 K on the original ledger, but gives 60.91 K in system withholding and adds a severe miss there.

Only 15 historical records have reported widths. The full diagnostic covers 2/15 versus 1/15 for Study 38 and lowers the largest distance beyond a width from 50.12 to 32.20 K. On the overlapping 29-row qualified panel the maximum remains 53.37 K and strict passes remain 16/29. Width coverage goes from 2/11 to 3/11. Missing widths were left unknown. The three quaternary rows cannot establish a performance trend. See [numerical panel](cycle9/results/numerical.csv), [curve diagnostics](cycle9/results/shape_counts.csv) and [grouped tests](cycle9/results/diagnostic/held.csv).

[Design](cycle9/PLAN.md) · [Scientific review and derivations](cycle9/REVIEW.md) · [Earlier cycles](CYCLES46.md)

## Priorities for the next decision

1. **Resolve records 15 and 751.** At their nominal NaF–KF–CsF compositions, comparable final-melting assignments require >76.47 K separation for the strict goal. The maximum achieved by any main-library equation is 12.60 K. By the triangle inequality at least one misses by ≥41.93 K. Recover feed conventions and phase identity before enlarging the basis.
2. **Constrain the binary integrals.** For LiF–RbF, prioritize independent Li-side chemical potentials and calorimetry, checking the two historical diagram versions independently. Use partial chemical potentials as integral constraints on positive curvature. Preserve the pure limits and compare both the binary and its descendants. For LiCl–CsCl, resolve the historical invariant before treating +32 K as a remaining liquid effect.
3. **Test the Rb-rich branch against independent information.** For 524, first and last melting give very different answers. Require evidence of the final solid and a neighboring feed or independent activity before interpreting the selected shell. Continue to report the original score unchanged. Do not add further fitted terms to compensate for unresolved event identity.
4. **Keep the strict target visible.** The earlier LiF–CsF conflict at the same nominal feed alone leaves a minimum 12.8 K maximum distance outside the two printed intervals for a single common prediction. Any future claim of universal success requires resolving that conflict and retaining the audit trail.

## Verification and replay

From the extraction root, run the following with Python 3.13 and the scientific environment used for [cycles 4–6](CYCLES46.md).

```bash
sha256sum --quiet -c MANIFEST.sha256
bash research-cycles/replay79.sh
```

The replay checks the historical input hashes and rebuilds all three result directories. [Independent checks](cycle9/verify79.py) recalculate the 63 full score rows, compare projected partial potentials with adaptive integration, check the free-shell limiting probability and marginal constraints, and compare direct temperature roots with the symbolic cache for the finalists. The three panels contain 3,168 derivative tests. Broad and focused stability results are sampled. The clean extracted replay reproduced the full result directories byte for byte, including the figure. Counting model rows includes repeated controls. The models are research comparisons and have not been qualified for engineering predictions.
