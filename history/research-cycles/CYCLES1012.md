# Molten salts | Cycles 10–12

**Keep Study 38 as the research reference.** No new formulation passed the accuracy, transfer, curve and stability requirements together. The strongest result is a way to decide what physical response the two most difficult NaF–KF–CsF records actually require. We can test that response before considering any additional liquid term.

[Protocol](PROTOCOL.md) · [Original plan](cycles10-12-plan/PLAN.md) · [Comparison figure](cycle12/results/comparison.pdf) · [Reproduction script](replay1012.sh)

![NaF activity contrast, historical LiF–RbF reversal and LiF–KF–CsF instability](cycle12/results/comparison.png)

[Follow-up on additional data and collective molecular response](collective/README.md)

[Mathematical feasibility and transfer in NaF–KF–CsF](feasibility/README.md)

## Decision table

All rows use the same 391 temperatures in 34 systems. RMS, system RMS, mean of the four largest system maxima and peak are in K. A system passes only if every absolute error is strictly below 10 K. The 302 binary, 86 ternary and three quaternary measurements remain separate in the score files. No continuous liquid parameters were fitted, no molecular simulations were run and no event was reassigned.

| Model | RMS | System RMS | Worst four | Peak | <10 K | >40 K | Passing systems |
|---|---:|---:|---:|---:|---:|---:|---:|
| Study 38 | 15.16 | 17.97 | 56.02 | 60.31 | 245 | 10 | 8 |
| Project SP | 18.26 | 29.22 | 78.17 | 97.94 | 256 | 20 | 6 |
| Core without extra terms | 18.06 | 28.64 | 82.48 | 108.52 | 229 | 16 | 6 |
| Core with three molecular moments | 17.91 | 28.58 | 82.18 | 108.98 | 229 | 16 | 6 |
| Core with net triangle | 18.06 | 28.65 | 82.47 | 108.51 | 229 | 16 | 6 |
| Core with net square | 18.06 | 28.64 | 82.48 | 108.52 | 229 | 16 | 6 |
| Study 38 with NaF–KF S2, diagnostic | 15.01 | 17.87 | 53.32 | 59.62 | 246 | 10 | 8 |
| Study 38 with net square, diagnostic | 15.16 | 17.97 | 56.02 | 60.31 | 245 | 10 | 8 |
| Study 38 with induction square, unstable | 15.22 | 17.96 | 55.57 | 60.12 | 238 | 9 | 8 |

[Binary reconstructions](cycle11/results/scores.csv) · [Loop variants](cycle12/results/scores.csv) · [Worst four](cycle12/results/tail.csv). All tabulated loops use distance weighting. The five-choice core retains the original binary terms and removes the archived multicomponent corrections. Core variants count up to eight choices for the moment models and ten for the loops. The assessed binary replacements and additions to the full parent are diagnostic controls. Neither class qualifies for promotion under the budget.

Study 38's largest errors are 60.31 K on NaF–KF–CsF, 60.12 K on NaF–KF–RbF and 53.49 K on LiCl–CsCl. It lies within only 1 of 15 reported widths and misses the worst interval by 50.12 K. On the [29 source-qualified rows](cycle12/results/numerical.csv), 24 of which overlap the ledger, Study 38 gives 19.37 K RMS, 22.96 K system RMS, 53.37 K peak, 16 strict passes and 2/11 inside widths. The largest interval miss is 22.02 K. The bare core improves this subset's RMS and peak to 18.23 and 41.29 K, while losing two strict passes and one width. The subset is too small and too closely related to establish independent transfer. Missing widths remain unknown.

## What each cycle changed

**[10 · Thermodynamic response](cycle10/REVIEW.md)** — For a possible last crystal, compare the gain in scaled precipitation drive between feeds at a common temperature, C, with the thermal loss Q required across the target windows. At least one trial composition needs C>Q. Both controls fail this necessary condition in three of 17 ordered pairs under the assumed phase set and conventional upper crossing. The other 14 are inconclusive. This does not exclude other phases or a different event interpretation.

The reported eutectic at 24.00/21.00/55.00 mol% NaF/KF/CsF and a redrawn upper mark at 25.30/20.65/54.05 mol% differ by 96.47 K. Study 38 gives 11.31 K separation. Under its transfer enthalpies, a stable liquid would require a maximum directional curvature relative to ideal above 5.32 somewhere along the specified path. The largest sampled value is 0.90. A separate [stress test](cycle10/results/uncertainty.csv) explores digitization and assay shifts without treating them as measured uncertainties. See the [decision before cycle 11](cycle10/BRAINSTORM.md).

**[11 · Integrated binary constraints](cycle11/REVIEW.md)** — Reconstructing LiF–RbF from two endpoint potentials and an equimolar Gibbs value cuts the mean Li partial potential difference from the parent from 188.53 to 23.78 J/mol. The temperature RMS rises from 28.18 to 28.60 K. Two historical diagrams reverse the ranking of Study 38 and the assessed SP implementation. The third moment can copy a parent accurately while preserving its bias.

The attractive NaF–KF S2 result shifts both troublesome temperatures by about 10 K in the same direction. In [source withholding](cycle11/results/reserved.csv) the diagnostic selector loses its peak advantage and system RMS rises to 18.04 K. The substitution drops resolved slope matches from 43 to 41 out of 45 and raises within-phase turns from two to four. See the [decision before cycle 12](cycle11/BRAINSTORM.md).

**[12 · Closed contact loops](cycle12/REVIEW.md)** — We solved fixed-composition three- and four-site rings and the corresponding infinite chain. All 24 combinations failed both targeted drive tests. At the inherited net energy the triangle changes the NaF contrast by 0.008 J/mol. The conditional deficit exceeds 1863 J/mol. A [spectral bound](cycle12/results/spectrum.csv) explains why closure has little effect at these states. The induction-only square reduces one severe miss on the archived parent but predicts an unstable homogeneous liquid at record 741. The split lowers G at both the reported and predicted temperatures. It may not be used as a stable single-liquid prediction.

The final [cycle 11](cycle11/results/reserved_folds.csv) and [cycle 12](cycle12/results/reserved_folds.csv) selection runs exclude the 33 NaF–CsF binary temperatures from all rankings. Both compact candidate pools retain Study 38 in every system, source, broad provenance, halide and cation fold. Historical model development used this archive, so all transfer results are retrospective. The strict target remains logically impossible on the unchanged ledger if both LiF–CsF records 108 and 120 describe the same equilibrium at the printed composition. Their 31.1 K separation gives a minimax error of 15.55 K, or a minimum worst distance of 12.80 K beyond their reported widths. Both rows stay in the scores.

## Recommended next decision

1. **Resolve event identity first.** Seek the original records behind 15 and 751, including cut composition, primary solid, heating or cooling protocol and definition of the reported arrest. At 524 distinguish first melting (+5.83 K modeled error) from final melting (+60.12 K). At 108 and 120 determine whether the same feed and boundary were actually measured. Require independent evidence before any label change.
2. **If NaF is the last crystal**, use the [activity test](cycle10/results/activities.csv). At 937.67 K the Study 38 ratio is 1.042. Holding transfer enthalpy fixed requires a ratio above 1.324. Holding the activity contrast fixed instead requires a mean transfer enthalpy below 3.65 kJ/mol versus 24.63. Seek existing neutral NaF activity ratios or partial enthalpies for these feeds. A stable-liquid comparison above both boundaries needs independently constrained thermal continuation down to the test temperature. If the solid differs, recompute the weighted trial for that phase.
3. **Reopen model development only with a discriminating constraint.** For LiF–RbF prioritize independent Li-side activity and calorimetry. For ternaries require the signed change in C−Q and the single-feed 524 drive before any symbolic search. Carry the identical-species and small mass-balanced split checks into future work. Avoid a tunable multiplier on the current loop energy.

## Reproduction

From an extracted archive run the commands below in a Python environment with NumPy, SciPy, pandas and Matplotlib and the prior study dependencies. Use the archive manifest before rerunning, since generated files may differ between environments.

~~~sh
sha256sum --quiet -c MANIFEST.sha256
bash research-cycles/replay1012.sh
~~~

[Verification](cycle12/verify.py) recomputes scores, checks 170 path integrals, tests stability results and assembles the tail summary. The cycle 11 and 12 tables include 36 and 27 configurations respectively, including controls. Derivative checks cover 896 and 1536 states respectively. The 29-row panel and curve sections must never be added to the 391 observations as independent data. The archive includes the transcribed inputs, earlier studies and source audits. Original historical papers remain at their referenced locations.

The extracted replay was completed in stages after an interruption during curve generation. The three result directories matched the working results byte for byte, including all eight curve sections. These checks establish numerical reproducibility in this environment. The proposed molecular contact scale and the experimental event assignments still need independent evidence.
