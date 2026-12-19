# A local chloride improvement and its limits

[Source audit](DING.md) · [Equations](NETWORK.md) · [Phase checks](BOUNDS.md) · [Summary PDF](results/research.pdf) · [Experimental contrasts](CONTRAST.md)

**Decision.** Keep two closely related hypotheses for a targeted physical test. Keep Study 38 as the general reference. The local equations were developed after inspecting the ternary errors and share the same binary limits. They cannot resolve the main historical discrepancies.

## Paired comparison

The 100 readings comprise 68 historical, 18 Lu and 14 Basin upper temperatures. The first 68 already occur in the main 391. No result here replaces an original value. For first melting the dry assembly must span the feed. For final melting the equilibrium solid with highest precipitation drive is selected at liquid composition equal to the feed. Solve for the root of maximum drive using the same pure standards throughout.

| Liquid | Solid | RMS K | Equal-system RMS K | Worst K | Strict passes | Complete systems /4 |
|---|---|---:|---:|---:|---:|---:|
| Study 38 | archived | 6.41 | 6.65 | 17.80 | 87 | 1 |
| SP | archived | 8.78 | 9.22 | 28.82 | 79 | 1 |
| Study 38 | 100 | 6.07 | 6.24 | 18.32 | 91 | 1 |
| SP | 100 | 8.43 | 8.53 | 28.82 | 82 | 1 |
| Full network with exchange | 100 | 7.32 | 6.49 | 25.72 | 85 | 2 |
| Thermal reduction with exchange | 100 | 6.99 | 6.24 | 24.95 | 86 | 2 |
| Directional energy, smallH | 100 | 5.74 | 5.39 | 17.80 | 93 | 2 |
| Directional entropy, smallS | 100 | 5.72 | 5.34 | 17.80 | 93 | 2 |
| smallS | 24.7 | 5.82 | 5.34 | 19.75 | 93 | 1 |
| smallS | archived | 6.00 | 5.60 | 17.80 | 89 | 1 |

[All 74 pairs of liquid and solid](results/hundred_scores.csv) include the three worst systems and counts above 40 K. None in the table exceeds 40 K. For smallS with 100 the largest errors by chemistry are Li–K 17.80, Li–Na 15.75 and Li–Na–K 9.46 K. The overall maximum is 0.0000013 K **higher** than archived Study 38. It remains the same for scientific purposes. The two modifiers tie on all binary observations. The small difference of 0.02 K in total RMS gives little basis to choose between mechanisms.

The [seven misses](results/hundred.csv) are +15.75 K on Li–Na ID 140, +13.04, +17.80 and +17.22 K on Li–K IDs 163, 164 and 166, +13.90 K at Lu's Na-rich binary onset, and −10.15 and −11.99 K on Basin at 60 and 70 mol% KCl. Of the 14 upper readings with stated ±2 K width, just 2 are inside, with maximum and RMS distances outside of 9.99 and 4.46 K. Even a perfect ternary correction cannot alter these binary failures. Existing calibration, digitization and correlated source biases require separate treatment.

### What the solid choices mean

The archived case (W=0 as a file label) uses the old separate crystal options including pure LiCl and KCl. For W=24.7 or 100 kJ/mol the homogeneous solid has ideal entropy and excess energy

    yL yN [7500+4600(yL−yN)] + yL yK W
    + yN yK [15972+T(32.796−5.598 ln T)+1639(yN−yK)]

with W converted to J/mol. Complete solid separation is allowed. This specification changes **both** the Li–Na interaction and the ternary crystal composition space. The small update 5.593→5.598 in the NK term shifts the [tested endpoints](results/logarithm.csv) by at most 0.365 K. Compare common crystals when attributing differences to liquids. Refer to [the sources and sectional minimization](SHARED_DESIGN.md) and [independent support checks](BOUNDS.md). The two W values are discrete assessed choices. They do not span a measured confidence interval.

### How the ternary result was obtained

At the higher W, replacing the symmetric entropy correction by the small-modifier rule changes Li-rich and K-rich 9% NaCl **upper** errors from +12.82/−13.08 K to +9.46/−6.07 K. For 27 and 18% NaCl at fixed 55% LiCl the corresponding errors are −2.32 and −0.27 K. All five first melting errors remain negative. [smallS](results/directed_scores.csv) gives 5.34 K RMS on the nine, with peak 9.46 K, against 8.70/18.32 for Study 38 and 9.64/22.63 for SP under the same solid. Reversing the favored ion raises the peak to 20.00 K. A separate historical ternary temperature (ID 16) has a +5.00 K upper error. The original reaction label still requires verification.

The [composition check](results/sensitivity.csv) tests each of the six changes obtained by adding .005 to one fraction and subtracting .005 from another. The worst error rises to 13.27 K and just seven of nine readings pass at every tested feed. A separate common calibration sensitivity of ±2 K permits 11.46 K and leaves eight robust passes. The two together permit 15.27 K. These are stresses, without an inferred error distribution. Under the [alternate crystal](results/soft_scores.csv) the nine ternary temperatures have a better RMS of 4.51 K but a worse maximum of 10.82 K. The archived crystals give 14.16 K peak. This is precisely the kind of average-versus-worst tradeoff the protocol protects against.

## Shape and equilibrium

Across [eight 151-point paths](results/section_stats.csv) to 30 mol% NaCl, each first- and last-melting locus has one sign reversal in finite differences after ignoring differences below 10⁻⁶ K. On the high-penalty smallS section the first-melting minimum is near 8% and the liquidus minimum near 5.87%. The path need not go through the stationary two-solid minimum. The 5.87% and 9.26% switches along this section correspond to two co-supporting solids. Near the second, the last solid changes from 93.4% KCl to essentially equal LiCl and NaCl. The weaker penalty moves the second switch to 8.85%. Study 38 with the stronger penalty has a switch at 7.85% between two Li-majority solids and a continuous majority change at 8.29%. [Inspection of the full crystal fractions](results/switches.csv) distinguishes 12 two-crystal switches and five continuous majority changes flagged by the scan. It is a targeted numerical search. Other narrowly spaced switches could escape the mesh.

For smallS, W=100, the **stationary two-crystal trough minimum** is at 616.785 K, liquid 54.58/8.06/37.37 mol% Li/Na/K. The positive solid amounts are .605 and .395. At 617.116 K a **four-phase transition** has liquid 54.06/8.94/36.99 and signed coefficients .713, −.108, .395. A crystal is produced on heating. This prevents treating the upper reaction as a three-solid eutectic. The full network gives 619.769 and 620.170 K. Its lower point is close to the literature calculation at 620 K, 55/8/37, a reconstruction check using related inputs. See [phase fractions and reaction direction](BOUNDS.md) and [the apparent transition reported by Ding](DING.md).

## Withholding

[Re-selection](group42.py) compares 29 combinations of the retained binary models and local corrections, ranking training peak first, then equal-system RMS, rounded to 0.00001 K. Ties favor the archived reference, then Study 38. Further ties use solid code and name. Only combinations actually tested enter. The exclusions happen after the forms and the assessed constants were known. This tests selection stability. True external validation still requires an unseen source. The archived source numbers are grouping keys and cannot guarantee independent laboratories.

| Omitted in turn | RMS K | Equal-system RMS K | Peak K | Strict passes /100 | Fully passing /4 |
|---|---:|---:|---:|---:|---:|
| Ten source keys | 6.26 | 6.17 | 17.80 | 88 | 1 |
| History, Lu or Basin in full | 6.48 | 6.37 | 19.75 | 88 | 1 |
| Each chemistry | 6.07 | 6.24 | 18.32 | 91 | 1 |

[All folds](results/held.csv) · [Cross-validated summaries](results/held_scores.csv). With Lu completely removed, the conserved entropy triplet with archived solids wins the training comparison and misses by 17.16 K on Lu. With the whole ternary chemistry removed, the procedure selects the original liquid with common crystals. No robust improvement in peak error. [Ledger accounting](results/bookkeeping.csv) illustrates how replacing only the original 68 numbers with these local results would still leave a peak of 60.31 K, 245/391 passes and 8/34 complete systems for smallS at W=100. This arithmetic exercise leaves higher mixtures untouched and cannot represent a consistent global embedding.
