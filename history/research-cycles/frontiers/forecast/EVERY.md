# How many LiCl–KCl temperatures are necessary?

[Assumptions and experimental table](BASIN.md) · [Decision intervals](../results/forecast/design_predict24.csv) · [All qualifying subsets](../results/forecast/design_complete.csv) · [Composition uncertainty](../results/forecast/assay_checked.csv) · [Examples that defeat a guarantee](../results/forecast/assay_obstruction.csv)

## Precise claim

Consider 14 specified interior mole fractions, with the measured final-melting values of [Basin et al.](https://xylenepower.com/LiClKClEutectic.pdf#page=1) revealed only for the chosen inputs. For each unmeasured feed ask for one temperature within **strictly 10 K** of every possible reading, including an independent bounded ±2 K measurement error. Use the same two fixed pure-crystal standards and a common stable liquid with ordinary melting between 600 and 1100 K. Assume the [Sangster–Pelton Eq. 44 mixing heat](https://srd.nist.gov/jpcrdreprint/1.555803.pdf) is temperature independent and the dimensionless excess entropy curvature varies by at most 24 per unit of LiCl fraction. These are hypotheses. The source gives no such smoothness guarantee. No eutectic or primary labels are supplied.

**Seven inputs are necessary and sufficient at the reported compositions.** Exactly six out of 3,432 seven-element subsets work. Each includes x = .300, .400, .500, .651 and .710, one of .1009 or .200, and one of .549, .550 or .580. The design with the smallest proved upper radius takes .200 and .580. The other seven predictions follow.

| x LiCl | Equilibrium range, K, outward | Midpoint, K | Measured, K | Error, K | Worst allowed reading error, K, upper |
|---:|---:|---:|---:|---:|---:|
| .1009 | 1002.71–1009.06 | 1005.88 | 1009.15 | −3.27 | 5.17 |
| .549 | 660.27–673.60 | 666.94 | 665.15 | +1.79 | 8.67 |
| .550 | 658.94–672.34 | 665.64 | 663.15 | +2.49 | 8.70 |
| .586 | 629.08–637.86 | 633.47 | 630.15 | +3.32 | 6.39 |
| .601 | 643.87–651.53 | 647.70 | 644.15 | +3.55 | 5.83 |
| .800 | 778.33–790.20 | 784.27 | 785.15 | −.88 | 7.93 |
| .900 | 837.70–845.81 | 841.76 | 841.15 | +.61 | 6.06 |

The guarantee uses unrounded estimates. All seven predicted intervals overlap measured ±2 K intervals. Three individual midpoints are within ±2 K. The largest excess over that width is 1.55 K. The underlying simultaneous compatibility check is stronger than marginal overlap. One [explicit construction](BASIN.md) already satisfies all 14 measurement intervals. A different [single Gibbs liquid](compatible_curve.py) reproduces the seven selected inputs within ±2 K and all seven predicted midpoints within 0.0501 K, simultaneously, with L<24. Its [verified](check_curve.py) RMS and worst errors on omitted readings are 2.53 and 3.50 K, with bound <8.746 K including reading uncertainty. These constructions use many auxiliary intervals and serve only to establish feasibility. The minimax midpoints themselves need not define a thermodynamic function.

This is a retrospective answer conditional on the **realized inputs**. All feeds and readings were available when comparing designs. For the lower bound a design is a fixed subset and observations at other feeds are unknown. No information about omitted temperatures may be inferred from how the subset was selected. The count need not hold for other realized data, a new batch, unknown phase topology, intermediate feeds, a correlated calibration model, or an unrestricted liquid. The two pure temperatures in this source miss the fixed project anchors by more than the stated ±2 K. The full 16-reading source is inconsistent at that width.

## Why seven and why these seven?

1. Search upper bounds by [exact moment propagation](MOMENTS.md). On a sorted list the primary identity changes only once. Enumerate every split consistent with the training temperature intervals. For both solid drives require a nonpositive value at the upper temperature. Require at least the assigned drive to be nonnegative at the lower temperature. Test all allowed splits, without choosing the winner from the withheld temperature. At a target bound each drive separately from above and below. The maximum of lower drive roots and maximum of upper drive roots bound final melting for each split. Take the outer extremes over all surviving splits. Releasing some stability constraints here can only widen the range.
2. [Verify](check_every.py) each split rejection or probe sign with rational multipliers, outward kernel integration and interval logarithms using the [dual argument](BASIN.md). Move target temperatures outward by .0002 K and retest. For the interval [a,b], a midpoint gives an absolute-error bound (b−a)/2+2 K. The strict cutoff on full width is 16 K.
3. For impossibility, construct two liquids consistent with the very same reported temperatures on a subset. Use continuous piecewise linear k=f″ with |k′|<24 and k>−7. The ideal term supplies at least 4, and H″/(RT)≥34386/(1100R)>3.75. This gives global strict stability. Both drives are positive at x=.582 at 600 K, and each pure drive is negative at 1100 K. Monotonicity, positive transfer heat and the pure limits ensure one ordinary eutectic and the whole liquidus in range. [Check](check_opponents.py) all input intervals and bracket each target root to ±.0001 K by direct rational integration and interval signs. The assumed side in the search is immaterial to this verification.
4. If the target roots are more than 16 K apart, shifts of −2 and +2 produce possible readings more than 20 K apart. No estimate can satisfy both. The same pair excludes **every subset** of its common inputs. Thus a successful design must intersect the complement of every such input set. [29 pairs](../results/forecast/design_pairs24.csv) eliminate all 6,476 sets of size zero through six and 3,418 of size seven. [Eight more pairs](../results/forecast/design_other_pairs.csv) eliminate eight remaining designs at seven. [Direct enumeration](check_design.py) and [completion](check_complete.py) verify the count and the positive bounds on the six others. The search uses floating-point solvers. The proof checks use no optimization software.

The argument is a finite design application of [optimal recovery with observation errors](https://foucart.github.io/publi/OR_Uncertainty_v2.pdf#page=1). Uncertainty-aware experiment selection also has [CALPHAD precedent](https://www.sciencedirect.com/science/article/pii/S0927025622003366). The specific research claim worth testing is the combination of indistinguishable stable liquid pairs, crystal switching, and verified phase-based bounds to establish a *minimum number of measurements* under an explicit error requirement.

## How composition uncertainty changes the cost

Allow independent changes up to δ in x at every measured and unmeasured feed. By stability the K drive falls and the Li drive rises with x. For training use the most permissive end of each feed interval for each inequality. This relaxes the shared feed constraint. For the target use the most adverse end for each sign, including opposite ends for the two lower bounds. Feed order is checked for training in every test. Positive bounds can be conservative. For failure use actual shifted feeds for each example, the same composition for both drives within each sample.

| δ in x | In mol percentage points | Minimum count | Example and verified reading bound |
|---:|---:|---:|---|
| 0 | 0 | 7 | Selected set, <8.696 K |
| .00040 | .040 | 7 | Selected set, <9.913 K |
| .00050 | .050 | 8 | Add .586, <8.461 K |
| .00100 | .100 | 8 | Add .550, <9.823 K |

[All six seven-input sets fail at .0005](../results/forecast/assay_obstruction.csv) by direct counterexamples. The smallest separation exceeds 16.403 K. Any design already excluded at δ=0 remains excluded. Conversely, a bound at larger δ also holds at smaller δ. Thus seven suffice up to .0004, eight are necessary and sufficient from .0005 to .001. This is a sensitivity analysis. The actual source assay uncertainty remains unknown. The four tested augmentations at .002 have insufficient bounds. [Search](assay_pairs.py) · [Verifier](check_assay.py).

## What if a single measurement is missing?

At L=24 and exact feeds, .300 and .400 are individually indispensable. Holding each out in turn gives [observed](../results/forecast/every_checked.csv) errors below 3 K for these two. But [two admissible worlds](../results/forecast/opponents_checked.csv) differ by over 21.44 K and 21.81 K respectively. Even a perfect thermometer at the target cannot supply a robust 10 K prediction before the measurement. This explains why choosing which seven to retain can succeed when an arbitrary thirteen do not.

| Ceiling L | RMS / max on 14 single omissions, K | Certified maximum radius including ±2 K |
|---:|---:|---:|
| 16 | 3.07 / 5.39 | <9.261 K |
| 17 | 3.10 / 5.59 | <9.778 K |
| 17.505 | 3.11 / 5.62 | <9.99975 K |
| 22.21 | 3.18 / 5.76 | <11.999 K |
| 24 | 3.21 / 5.81 | <12.925 K |

The critical ceiling is between **17.505 and 17.51** for a reading and **22.21 and 22.22** for equilibrium itself. At the respective upper edges, explicit examples differ by over 16.0026 and 20.0047 K at .300. The precision concerns the mathematics of this scenario. There is no experimental basis for that many digits. The [full 14](BASIN.md) require L>15.7528, so the passing class is nonempty. Tighter ceilings were selected after seeing the full data. An [adaptive trial](../results/forecast/every_scores.csv) based only on the training minimum times 1.25, with floor 6, underestimates the full-data requirement in two folds. A 1.5 factor protects only twelve by the 16 K span rule.

## Fair comparisons and negative controls

[Comparators](controls.py) · [Results](../results/forecast/control_scores.csv) · [External markers](../results/forecast/across_scores.csv) · [Sequential designs](../results/forecast/sparse_scores.csv)

Each column gives RMS / maximum error in K. The controls take the same inputs and fixed pure anchors where applicable. The two unchanged parents use no newly supplied readings. Linear residuals interpolate the measured minus parent temperature in x. No temperature interpolant implies a stable Gibbs energy.

| Method | Selected set, 7 omitted | Single omissions, 14 | Different series, 21 |
|---|---:|---:|---:|
| Phase bounds, L=24 | 2.53 / 3.55 | 3.21 / 5.81 | 10.26 / 27.54 |
| Linear T | 7.40 / 12.58 | 6.31 / 10.50 | 9.97 / 27.34 |
| PCHIP | 7.55 / 10.64 | 3.55 / 7.96 | 8.85 / 19.25 |
| Study 38 plus linear residual | 4.03 / 5.76 | 3.19 / 5.88 | 9.97 / 20.04 |
| SP plus linear residual | 7.92 / 18.72 | 5.00 / 14.86 | 8.95 / 16.91 |
| Study 38 | 4.55 / 6.23 | 6.10 / 11.99 | 7.64 / 17.80 |
| SP | 11.78 / 19.90 | 10.61 / 19.90 | 11.61 / 28.82 |

On the six admissible designs the phase midpoint beats the Study 38 residual RMS on two and worst error on four. Results overlap across designs. The adaptive sampling rule, starting at x=.5,.71,.2 and then taking the widest range, requires nine measurements for a numerical radius below 10 K at L=24. Six inputs give worst observed 5.68 but radius 12.92. Even a good empirical point estimate can lack a small guaranteed error.

Freezing the selected seven and moving to the two historical series gives **11/11 below 10 K** on SP ref. 33, RMS 5.59, maximum 8.42, and **4/10** on ref. 88, RMS 13.67, maximum 27.54, signed bias +12.34 K. Marker widths are unavailable. The nominal ±2 for the primary table does not transfer automatically. The sources were already known, and SP is linked to these data. No recalibration, omission or change in benchmark eligibility. The broader [source withholding test](README.md) remains negative. The results justify investigating design and thermodynamic constraints. They cannot establish a universal activity model or a transferable 10 K predictor.

The largest error occurs at ID 164. This is the [known digitized square](../../cycle3/DING.md) near x=.60222 and T=621.27 K. Its order relative to the Basin reading at .601 reverses the expected Li-rich branch. A full pixel can change that order. The source is unverified. Keep the error in the score and avoid interpreting it as evidence for a microscopic mechanism.

## How much uncertainty in mixing heat is tolerable?

[Search](heat_stress.py) · [Signed bounds](check_stress.py) · [63 scenarios](../results/forecast/heat_stress.csv) · [164 additional designs and scenarios](../results/forecast/ninth.csv) · [Additional checks](check_ninth.py)

At a reference temperature U define f by subtracting ideal mixing and H₄₄/(RU) from the dimensionless Gibbs energy. Keep the same L on this residual at U. Suppose the difference between each true partial mixing enthalpy and the Eq. 44 partial is bounded in magnitude by B J/mol along the thermal path. Gibbs–Helmholtz then bounds each unknown change in dimensionless partial by

    B |1/T − 1/U| / R.

This allows temperature-dependent excess enthalpy. Require a stable liquid and decreasing drives as before. The verifier subtracts every such penalty, including the target's, from the dual margin, after exact cancellation. Relaxing correlations gives a conservative outer interval. U is part of the smoothness hypothesis. The minimum count proofs at B=0 remain lower bounds because the class contains those examples. The table gives upper witnesses only. A number above 10 does not show that no sufficiently narrow interval is possible.

At U=800 K the maximum upper radii in K, including ±2 K on the prediction, are as follows. The eight-input example adds .55. Nine adds .80. Ten adds both .80 and .586 to the eight. Entries here round to nearest.

| Inputs | Assay δ | B=0 | B=25 | B=50 | B=100 | B=250 |
|---|---:|---:|---:|---:|---:|---:|
| 7 | 0 | 8.695 | 9.070 | 9.439 | 10.164 | 12.309 |
| 8 | 0 | 7.930 | 8.170 | 8.403 | 8.844 | 11.797 |
| 8 | .001 | 9.823 | 10.024 | 10.220 | 11.244 | 14.538 |
| 10 | .001 | — | 7.052 | 7.399 | 8.115 | 10.362 |

At .001 and B=25, four of the six additional single measurements restore a bound below 10, the best at x=.80 (<9.584 K). At B=100, four of 15 pairs do so. At 250 even the best of the 20 tested triplets gives a radius above 10. When adding .549 as well as .55, either order is possible. The checker enumerates both and verifies the same allowed phase memberships. For exact feeds and seven inputs, changing U from 650 K to 1013 K at B=100 changes the bound from 9.584 to 11.932 K. These are hypothetical partial-heat constraints. No measurements here establish that the actual melt meets them.
