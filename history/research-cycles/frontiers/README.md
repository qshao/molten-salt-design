# What can a molten-salt phase diagram predict with sparse measurements?

**Six-hour research assessment · 19 December 2026, 03:23–09:23 UTC**

[Three-page illustrated brief](report.pdf) · [Verified design and impossibility results](forecast/EVERY.md) · [Reproduction instructions](REPRODUCE.md) · [Research log](LOG.md) · [Original criteria](../PROTOCOL.md)

## Main finding

A conditional measurement-design result emerged for molten LiCl–KCl. Under the specified equilibrium, heat and smoothness assumptions, **exactly seven of 14 interior measurements are needed** to predict every remaining reading to strictly below 10 K at the recorded input values. Only six choices of seven work. One uses 20, 30, 40, 50, 58, 65.1 and 71 mol% LiCl. Its midpoint estimates give **2.53 K RMS, 3.55 K worst and a worst-case bound below 8.696 K** including another ±2 K temperature reading. Three of seven point predictions lie inside ±2 K. All seven intervals overlap the measurement bands.

![One stable liquid and the seven measured errors and upper bounds](design.png)

The left panel shows one physically consistent example from the seven inputs. On the right, green dots show midpoint errors, dark ticks the upper bounds, light green the reported temperature width, and the dashed line the target. A separate single-liquid realization differs from the midpoints by less than 0.051 K. Both a stable liquid and a single crossing of the two branches are required. The many auxiliary degrees of freedom certify existence. They fall outside the ten-coefficient limit for competing equations.

The [Basin table](https://xylenepower.com/LiClKClEutectic.pdf#page=1) was already known. Selection compared subsets of the same source. The guarantees apply to each **fixed** subset at those input values. They assume a homogeneous stable liquid, pure terminal crystals, ordinary melting, fixed pure standards, bounded measurement errors, and the [Eq. 44 mixing enthalpy](https://srd.nist.gov/jpcrdreprint/1.555803.pdf) extended from high temperature with zero excess heat capacity. The bound on variation of dimensionless excess entropy curvature, L=24, is a sensitivity assumption. The two pure readings miss the project anchors by +2.85 and −3.17 K in model-minus-data convention. The full sixteen-point series is inconsistent with these anchors at ±2 K.

### The price of unknown composition and heat

| Calibration scenario | Sufficient measurements | Upper error bound, K | What has been proved |
|---|---:|---:|---|
| Printed composition, fixed heat law | 7 | 8.696 | Minimum seven, all choices classified |
| ±0.040 mol percentage points | 7 | 9.913 | Minimum seven |
| ±0.050 mol percentage points | 8 | 8.461 | Minimum eight, add 58.6 mol% |
| ±0.100 mol percentage points | 8 | 9.823 | Minimum eight, add 55 mol% |
| Same ±0.100 plus ±100 J/mol in partial mixing heat at each T | 10 | 8.116 | Sufficient with added 55, 58.6 and 80 mol%, L on the Gibbs residual at 800 K |

These are tested scenarios. The actual assay and partial-heat errors are unknown. Each count refers only to the remaining feeds among fourteen. See [all assay bounds](results/forecast/assay_checked.csv), [heat bounds](results/forecast/heat_stress.csv) and [additional designs](results/forecast/ninth.csv).

### The evidence for a minimum

Gibbs–Duhem links both partial chemical potentials through one scalar curvature. The [finite moment construction](forecast/MOMENTS.md) captures the resulting drive inequalities under a smoothness bound. Enumerate all candidate phase assignments, then use rational weights and interval arithmetic to prove that a composition's final melting lies within an interval. A width below 16 K suffices for the strict 10 K prediction with another ±2 K reading.

The converse uses two explicit Gibbs liquids, stable at all compositions, that reproduce the same inputs but differ by more than 16 K at a required target. No single estimate can protect against both possible readings. Each pair eliminates many measurement choices. [Verified pairs](results/forecast/design_pairs24.csv) and [additional examples](results/forecast/design_other_pairs.csv) exclude all 6,476 subsets of size zero through six and 3,426 of 3,432 of size seven. The [six survivors](results/forecast/design_complete.csv) have explicit positive proofs.

This explains why omitting one crucial input can be worse than omitting seven well-chosen ones. At 40 mol% LiCl, two credible mathematical examples satisfying all thirteen other temperatures predict 815.89 and 837.70 K. Neither curve requires an unstable liquid. The data and chosen assumptions permit both.

## External evidence and failure modes

![Single omissions and transfer to two different historical sources](limits.png)

- Across 14 single omissions, the midpoint RMS and peak are 3.21 and 5.81 K. Study 38 plus simple interpolation of its residuals gives 3.19 and 5.88 K. The advantage lies in bounding ambiguity and choosing measurements. [Equal-information comparisons](results/forecast/control_scores.csv).
- Using the selected seven on two historical series, 11/11 in one pass and 4/10 in the other pass. Together RMS is 10.26 K and worst 27.54 K. Study 38 gives 7.64 and 17.80 K. The largest failure is a [disputed historical marker](../cycle3/DING.md). All markers remain in [the comparison](results/forecast/across_scores.csv). On the separate 101-target [source withholding test](forecast/README.md) at L=24, ±2 K and Study 38 thermal dependence, no target has a supported prediction. Missing information accounts for 16 and incompatible training constraints for 85.
- Using all 14 interior readings, withholding invariant values and labels, the [fixed-heat calculation](forecast/BASIN.md) places the eutectic between 625.39 and 628.24 K, with LiCl fraction .58054–.58308. The [later DSC onset](https://www.osti.gov/servlets/purl/3014398#page=12) of 627.05 K is inside. The original central reading of 625.15 K is outside by 0.24 K. The later data were retrieved after construction. This is one check, with a sample composition ambiguity, and separate from the seven-feed test.
- A [two-field calculation](forecast/JOINT.md) gives a similar temperature but 15.686–15.785 kJ/mol fusion heat, well above a [compiled estimate](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds61p2.pdf#page=243) near 13.10. The [calorimetric cycle](forecast/CYCLE.md), [shared references](forecast/DROP.md) and [measured heat capacities](forecast/INL.md) expose the uncertainty in thermal continuation. No single molecular origin is established.

## What happened to the compact predictive model?

**Retain Study 38 as the project reference.** No new candidate met the mandatory tests. No new molecular simulations or continuous parameter fits of predictive liquid equations were used. Numerical optimization constructs bounds and counterexamples and tests discrete molecular choices.

| Historical control | Point RMS, K | Equal-system RMS, K | Worst, K | Errors >40 K | Errors <10 K | Systems all pass | Inside reported widths |
|---|---:|---:|---:|---:|---:|---:|---:|
| Study 38 | 15.16 | 17.97 | 60.31 | 10 | 245/391 | 8/34 | 1/15 |
| Project Sangster–Pelton (SP) | 18.26 | 29.22 | 97.94 | 20 | 256/391 | 6/34 | 1/15 |

Study 38's worst systems are NaF–KF–CsF (60.31 K), NaF–KF–RbF (60.12 K) and LiCl–CsCl (53.49 K). For SP they are LiF–KF–RbF (97.94 K), NaF–KF–RbF (91.35 K) and LiF–CsF (64.72 K). Binary RMS slightly favors SP, 13.12 vs 13.26 K. Only three quaternary observations exist. The [score table](results/transfer/bridge/scores_extra.csv), [molecular exchanges](transfer/BRIDGE.md), [binary interventions](binary/README.md), [multicomponent tests](binary/MIXTURES.md) and [prior external comparisons](../validation/README.md) explain the decision. SP here is the project's implementation. No claim of superiority over a full evaluated database follows.

The strict goal remains useful as a diagnostic. Two [LiF–CsF readings](../CYCLES46.md) at the same nominal composition differ by 31.1 K. If both are the same equilibrium observable at the same state, a deterministic prediction must have at least 15.55 K maximum error. Even measuring distance to their reported bands leaves 12.8 K. Resolve state and event identity before attempting to fit away the discrepancy.

## Other advances worth keeping

1. Under the nominal 851.2 K invariant, inherited binaries, solids and Study 38 thermal law, the required global spread of liquid curvature relative to ideal mixing at 937.67 K lies between **19.528 and 19.53657** in the [simplex construction](theory/SIMPLEX.md). The [843 K alternative](theory/INVARIANTS.md) changes the result substantially. Exact interpolation fails badly on withheld sodium feeds. See [the first review](REVIEW1.md).
2. Independent ideal groups need implausibly large sizes under several scenarios. The [fixed-size](physics/ASSOCIATES.md), [mixed-size](physics/MIXED.md) and [scarce-cation](physics/SCARCE.md) results constrain model classes, without identifying clusters in a melt. The [four-feed counterexample](solids/FLOW.md) explains how pairwise compatibility can hide collective failure. See [the second review](REVIEW2.md).
3. [Neutral activity differences](forecast/DESIGN.md) provide a test independent of melting markers. At 913.15 K for LiCl fractions .582 and .950, ±.001 in each feed, the predicted ratios of activity ratios are 57.13–61.05 for Study 38 and 68.35–73.19 for SP. This is a proposed discriminator. [Transport effects](forecast/EMF.md) can make a raw single-electrode voltage unsuitable.

## Recommendation for AIChE Journal

Develop the **minimum-measurement and impossibility method** as the main research contribution. A second independently assayed simple eutectic, independent verification of the heat and curvature limits, matched conventional uncertainty-aware calculations and outside review of the proofs would change the publication assessment most. Preserve negative transfers and the caloric conflict. The present work supports a methods manuscript in development. It does not validate a universal salt equation, demonstrate microscopic quantum effects or establish mathematical priority. [Final review](REVIEW3.md) · [Initial plan](PLAN.md) · [Third-block plan](PLAN3.md).
