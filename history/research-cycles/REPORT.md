# Three research cycles on molten alkali halides

18 December 2026, 01:19–07:19 UTC · [Four-page PDF](cycle3/results/research.pdf) · [Next research plan](NEXT.md) · [Reproduction](cycle3/REPRODUCE.md)

**Decision. Keep Study 38 as the reference. The strict goal remains unmet.** The strongest new result is a falsifiable hypothesis for LiCl–NaCl–KCl. The general result is a set of thermodynamic tests that identify when changing a liquid equation cannot solve the apparent error. Both matter because an improvement in average error can conceal a failure in one salt system.

## The unchanged benchmark

The [protocol](PROTOCOL.md) requires every eligible absolute temperature error to be below 10 K. Equal-system RMS is the square root of the mean of the within-system mean squared errors. A system passes only if every reading passes. Only 15 of the 391 have numerical widths. No additional experimental uncertainties were invented.

| Model or diagnostic intervention | Point RMS K | Equal-system RMS K | Worst K | Below 10 K /391 | Above 40 K | Complete /34 | Inside widths /15 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Study 38 | 15.16 | 17.97 | 60.31 | 245 | 10 | 8 | 1 |
| Project SP | 18.26 | 29.22 | 97.94 | 256 | 20 | 6 | 1 |
| Substitute LiCl–CsCl binary | 14.45 | 17.53 | 60.31 | 258 | 9 | 8 | 1 |
| Substitute NaF–KF binary | 15.01 | 17.87 | 59.62 | 246 | 10 | 8 | 2 |
| Thermal shell with assignment, 12 contacts | 16.13 | 22.66 | 85.47 | 237 | 10 | 8 | 1 |
| Conserved population with repeat term | 15.24 | 18.72 | 68.27 | 246 | 10 | 9 | 1 |

[Binary changes and SP](cycle2/results/scores.csv) · [Local mechanism trials](cycle2/results/local_scores.csv) · [Conservation tests](cycle3/results/balance_scores.csv). Study 38's three worst chemistries are NaF–KF–CsF at 60.31 K, NaF–KF–RbF at 60.12 K and LiCl–CsCl at 53.49 K. The largest distance outside a stated width is 50.12 K. SP makes 11 more individual passes and doubles the count above 40 K. The NaF–KF exchange reduces the peak by just 0.70 K and adds two wrong slope signs and two internal turns. None is a replacement.

| Number of cations, fixed common anion | Observations | Study 38 RMS K | Worst K | Passes | Complete systems |
|---|---:|---:|---:|---:|---:|
| 1, pure salts | reference states | — | — | separate anchor checks | — |
| 2 | 302 | 13.26 | 53.49 | 204 | 4/20 |
| 3 | 86 | 20.54 | 60.31 | 39 | 3/12 |
| 4 | 3 | 12.80 | 21.09 | 2 | 1/2 |

The [row-level records](cycle2/results/temperatures.csv) give the two-cation subset by filtering study38 and n_cations=2. [Larger systems](cycle2/results/local_scores.csv) have their own summaries. Three quaternary temperatures cannot establish a decline in difficulty. On the separate [29 numerical liquidus temperatures](cycle1/results/numerical_scores.csv) spanning five systems, Study 38 gives RMS 19.37 K, equal-system RMS 22.96 K, peak 53.37 K, 16 passes, two complete systems and 2/11 inside widths. Twenty-four of these are already in the historical ledger.

## What changed in each cycle

**01:19–03:19 | Determine what a temperature constrains.** [Review](cycle1/REVIEW.md) · [Next decision](cycle2/PLAN.md). At xCsF=.75 in LiF–CsF, [IDs 108 and 120](../research-plan/records.csv) are 871.3±2.5 and 840.2±3 K. At fixed feed and for the same event, a single prediction has unavoidable worst error at least 31.1/2 = 15.55 K, or worst distance outside the intervals of at least 12.8 K. This conflict was known at entry. The new results go further. In NaF–KF–CsF the four upper markers require a directional curvature ratio of at least 1.789 under the stated reading stress. Study 38 and SP have upper bounds of 1.435 and 1.133. Under the listed solids, changing their energies alone cannot work. A different coexisting phase or a misassigned upper marker would change the inference. [Derivation and conditions](cycle1/FINDINGS.md). Two proposed LiF–KF–RbF eutectics also lack the required mass balance with the chosen solids. The [earlier Oak Ridge reports](cycle2/ARCHIVE.md) support keeping the distinction between a minimum and a confirmed eutectic.

**03:19–05:19 | Separate liquid mechanisms from binary inheritance.** [Review](cycle2/REVIEW.md) · [Next decision](cycle3/PLAN.md). Testing 20 individual binary replacements and 24 molecular hypotheses showed that a better binary can worsen its higher mixtures. A [convex ensemble](cycle2/ENSEMBLES.md) made from the existing Gibbs equations cannot meet the target. Even an enlarged library with 464 ternary combinations leaves at least 73 historical and nine numerical readings outside the target under the fixed phase and final-melting assumptions if weights are independent of composition. The [condensate reanalysis](cycle2/VAPOR.md) also shows why a single vapor pressure is an ambiguous measure of a liquid interaction.

**05:19–07:19 | Test new physics and its limits.** [Review](cycle3/REVIEW.md) · [Next decision](NEXT.md). Allowing composition-dependent combinations of the same Gibbs functions still excludes 12 historical observations by value alone, 14 under a minimum curvature requirement at nominal inputs. One additional exclusion is sensitive to 0.1 K. [Supporting-plane analysis](cycle3/SUPPORT.md). Conservation of neighboring populations costs almost 8 K in the worst error. A revised [NaCl–RbCl assessment](cycle3/CHLORIDE.md) does well on early data and still fails later readings. The [LiF–NaF–CsF conflict](cycle3/ORDER.md) requires an event and composition audit.

## The local result worth testing

Retain the original binary liquid and shared radial and blocking terms. In this one ternary replace the higher-order correction by

    Δg = −8700 θ xLi xNa xK (1 + xLi − xK)   J/mol salt.

This is a mean contribution from a Na–K contact conditional on Li, with one extra site's environment counted asymmetrically. The prefactor is three times the assessed exchange. The alternatives θ=1 and θ=T/627.15 assign its origin to energy and entropy respectively. The [physical derivation and budget](cycle3/NETWORK.md) distinguish a proposed multiplicity from a measured microscopic mechanism. No quantum effect was established. The correction vanishes on every binary edge and both variants have a continuous liquid stability bound over the ternary simplex from 450 to 1500 K. No fresh molecular simulation or continuous liquid fit was used.

For the entropy variant with the 100 kJ/mol crystal, all nine reported [Lu ternary temperatures](https://doi.org/10.1360/TB-2019-0416) pass, 5.34 K RMS and 9.46 K worst. Reversing the modifier gives a 20.00 K peak. The alternate crystal gives 10.82 K and the tested half-point shifts of feed composition allow 13.27 K. On the broader [100-temperature chloride panel](cycle3/LOCAL.md), the same model passes 93, with 5.72 K RMS and a 17.80 K peak. All seven misses are binary. Only two of [Basin's 14 upper readings](https://xylenepower.com/LiClKClEutectic.pdf#page=1) lie within ±2 K. Re-selecting after withholding each source produces 88 passes and the same peak. [Ding's six heating onsets](https://publikationen.bibliothek.kit.edu/1000152021/149862459#page=15) all pass but the model systematically predicts melting too early. This is a retrospective lead.

**Highest-priority new measurement.** At 52.096/12.000/35.904 mol% LiCl/NaCl/KCl the original liquid and the directional alternatives predict different final melting temperatures even after changing the solid. [Precomputed predictions](cycle3/results/design.csv) and the [next plan](NEXT.md) specify a 663 K phase check, an 8.5% NaCl reaction heat test, and two independent liquid measurements. These can distinguish a genuine directional contribution from a compensation between liquid and crystal. The next advance requires evidence beyond another search on the same temperatures.
