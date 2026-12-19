# Molten salts | Cycles 4–6

**Keep Study 38 as the working reference. No candidate met the 10 K target or the transfer criteria.** The most useful result is a thermodynamic limit on what can be repaired by changing only the liquid. This is research evidence for common fluorides and chlorides of Li, Na, K, Rb and Cs. It does not establish engineering accuracy.

[Earlier findings](REPORT.md) · [Comparison figure](cycle6/results/tradeoff.pdf) · [Numerical certificate](cycle6/results/verified.csv) · [Replay](replay46.sh)

## What changed

| Test on the same 391 temperatures | RMS K | Equal-system RMS K | Maximum K | Below 10 K | Above 40 K | Systems passing /34 |
|---|---:|---:|---:|---:|---:|---:|
| SP implementation | 18.26 | 29.22 | 97.94 | 256 | 20 | 6 |
| **Study 38** | **15.16** | **17.97** | **60.31** | **245** | **10** | **8** |
| 4 · Directional entropy transferred to every triple | 18.59 | 25.86 | 92.50 | 228 | 18 | 7 |
| 5 · Saturating aligned induction | 19.28 | 26.64 | 95.29 | 230 | 23 | 9 |
| 6 · Best compact tree by peak then system RMS | 16.67 | 20.53 | 60.56 | 227 | 15 | 6 |
| 6 · Lowest peak, over budget | 15.06 | 16.57 | 53.49 | 243 | 11 | 8 |

![Tradeoff and three paired residuals](cycle6/results/tradeoff.png)

### Cycle 4 · Test transfer

The LiCl–NaCl–KCl directional entropy result was reproduced. All nine Lu readings pass with the high-penalty crystal, with a maximum of 9.46 K. Changing the crystal penalty gives 10.82 K. A competing strain–induction law passes those nine at the lower penalty and narrowly fails at the higher one. Neither transfers across the full ledger. [Plan](cycle4/PLAN.md) · [Review](cycle4/REVIEW.md) · [Brainstorm before cycle 5](cycle4/BRAINSTORM.md)

### Cycle 5 · Challenge the mechanism

A common-anion response, charge-conserving redistribution and competing shell populations gave distinct chemical potentials. The most aggressive field-driven shells produced negative curvature or missing melting crossings. A thermodynamic exclusion for a fourth-site model suggested checking a larger class mathematically. [Plan](cycle5/PLAN.md) · [Review and derivation](cycle5/REVIEW.md) · [Brainstorm before cycle 6](cycle5/BRAINSTORM.md)

### Cycle 6 · Learn the rule and test its limits

Of 650 symbolic expressions, 560 assigned distinct terms across the twenty triples and 90 were within the ten-choice budget under the stated counting convention. None improved the maximum while protecting equal-system RMS and avoiding new errors above 40 K. The guarded compact learner retained the reference in all folds. The lowest peak required 12 choices. Its improvement disappeared under the alternative solid and the larger search gave 76.91 K maximum on broad source-family withholding. An isolated six-site shell improved only record 524. [Plan](cycle6/PLAN.md) · [Review, equations and validation](cycle6/REVIEW.md) · [Complete screen](cycle6/results/screen.csv)

## Two findings worth pursuing

**NaF–KF–RbF at 21/5/74 mol%.** Under the final-melting interpretation of record 524, the solution must remain liquid at 904.15 K. On Study 38, every additive polynomial of degree ≤5 that preserves the binary edges leaves a positive precipitation drive of at least 532.79 J/mol if the liquid is stable at four additional compositions. Even at 914.15 K, allowing both the +10 K measurement width and 10 K model tolerance, the bound is 285.13 J/mol. Both solid variants give the same exclusion. Independent rational arithmetic verified coefficient cancellation. Base thermodynamic values remain numerical. This is conditional on feed, phase options, stability and event identity. No temperature error can be inferred by simply dividing the energy by a universal entropy. Degree six remains open on Study 38. The [earlier event audit](cycle1/REVIEW.md) found +5.83 K at first melting and +60.12 K at last melting. A preliminary eutectic assignment needs evidence of phase identity, liquid composition and reaction amounts.

**NaF–KF–CsF near records 15 and 751.** The archived nominal feeds are 24.00/21.00/55.00 and 25.30/20.65/54.05 mol%. The reported temperatures differ by 96.47 K. If both are comparable last-melting events, two errors strictly below 10 K require a predicted difference above 76.47 K. Study 38 gives 11.31 K, the lowest-peak edit only 9.67 K. Both keep NaF as the leading solid along the [101-point path](cycle6/results/segment.csv). Increasing blocking lifts both predictions together. The new severe miss at record 15 is the consequence. This comparison uses nominal coordinates. The [earlier study of four digitized markers](cycle1/FINDINGS.md) gives an independent shape challenge with digitization allowances.

## Interpretation and next decision

The fixed ledger has 302 binary, 86 ternary and three quaternary rows. The reference and best-peak edit each fall inside only one of 15 reported widths. The maximum distance outside a width falls from 50.12 to 34.14 K. On the [separate 29-temperature panel](cycle6/results/numerical.csv), 24 rows overlap the ledger. Both the reference and best-peak edit pass 16/29 and cover 2/11 widths. The compact tree lowers that panel's maximum from 53.37 to 44.57 K but passes only 14/29 and covers 1/11. Widths were never imputed. A missing width is unknown uncertainty. Vapor results are sensitive to [protocol and gas speciation](cycle2/VAPOR.md).

1. **Resolve the event first.** Recover original heating traces, feed analyses and phase evidence for 524 and the paired Cs-bearing records where available. Separate onset, completion and true invariant constraints. Preserve the original ledger regardless of the outcome.
2. **Revisit the binaries before expanding the learner.** LiCl–CsCl record 8 stays at +53.49 K for every binary-preserving correction. The two nominal 75 mol% CsF measurements in LiF–CsF differ by 31.1 K. Even allowing their stated widths leaves a best possible maximum distance of 12.8 K to the two intervals. Check protocol and assay independently. A universally successful single-valued prediction on that unchanged pair is mathematically precluded.
3. **Test a constrained six-site population only if it gains independent support.** Use archived activity or calorimetric evidence to distinguish entropic occupancy from energetic association. Retain the binary limits and require stable curves, held-out improvement, no newly severe cases and the ten-choice cap. Keep the Li–Na–K chloride comparison as a separate local test.

## Reproduction

Run `bash replay46.sh` from this directory. It checks the three earlier cycles and frozen inputs, then rebuilds all tables and the figure. The source archive includes the earlier workspace inputs and a manifest. After extracting it, run `sha256sum -c MANIFEST.sha256 --quiet` at the extraction root, then `bash research-cycles/replay46.sh`. Tested with Python 3.13.11, NumPy 2.5.0, SciPy 1.18.0, pandas 2.3.3, SymPy 1.14.0 and Matplotlib 3.11.0. Analytic derivatives, projected Hessians, dilution limits and caloric identities were checked numerically. Each law undergoing stability tests uses 624 states and each curve comparison covers eight sections. Sampled checks give no global guarantee. No continuous parameter fitting or new molecular simulations were used.
