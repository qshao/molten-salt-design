# Scientific results and limits of prediction

[Manuscript](../paper/manuscript.pdf) · [Supporting Information](../paper/supporting.pdf) · [Reproduce these calculations](../README.md#reproduce-the-paper)

## Entropy and crystallization across five binary melts

Restoring the asymmetric part of the published excess entropy changes the liquidus at fixed composition and the temperature at which both crystals coexist with the liquid. Each row compares two liquid descriptions at fixed mixing enthalpy. Positive shifts mean a higher temperature with the published entropy. Deviations compare each calculation with the same observations.

| Mixture | Equimolar liquidus shift (K) | Eutectic shift (K) | Published RMS / max. (K) | Symmetric RMS / max. (K) |
|---|---:|---:|---:|---:|
| LiCl–KCl | +17.73 | −2.77 | 11.22 / 28.82 | 8.92 / 27.86 |
| LiF–KF | −11.18 | +0.34 | 5.50 / 13.08 | 4.63 / 8.40 |
| NaCl–CsCl | −21.26 | +7.47 | 5.93 / 9.01 | 14.98 / 24.46 |
| NaF–CsF | 0.00 | 0.00 | 15.51 / 37.13 | 15.51 / 37.13 |
| NaF–RbF | −2.54 | +0.76 | 11.76 / 35.85 | 11.01 / 34.35 |

The [eutectic calculations](../results/binary_eutectics.csv) and [temperature deviations](../results/binary_comparison.csv) use the functions in Tables S1, S20 and S21. NaF–CsF has zero excess entropy by assumption. The [101 literature readings](../results/binary_liquidus.csv) include 87 points read from figures and 14 tabulated LiCl–KCl points. Some sources overlap. The counts below 10 K in Table 5 describe agreement, with no claim of independent validation or uniform measurement uncertainty.

The [25 LiF–KF calorimetric comparisons](../results/fluoride_heat.csv) place 8 of 9 estimates within the reported uncertainties at 1121 K. At 1176 and 1360 K, respectively, 7 of 7 and 0 of 9 lie within the plotted bars. See Section S10 for the distinct uncertainty conventions.

## LiCl–KCl at 40 mol% LiCl

[![KCl saturation for two models with identical enthalpies of mixing](../paper/figure2.png)](../paper/figure2.pdf)

[Figure 5](../paper/figure5.pdf) compares the predicted crystallization of KCl in A, B and the [Sangster and Pelton assessment](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=13). In B the initial driving force is 64.83 J/mol of KCl. Crystallization lowers the Gibbs energy by 0.217 J/mol of feed as the remaining melt approaches saturation. The [consistency review](CONSISTENCY.md) gives the three equilibrium amounts and the two calculations of the Gibbs energy change.

[Table 1a](../results/transfer_bounds.csv) compares the same thirteen feeds with and without the five transfer constraints. At 830 K the transfers narrow the allowed width of the KCl chemical potential by about 11–13% at L = 12, falling to about 2–5% at L = 24. At L = 12 the largest driving force for precipitation falls by about 54–64 J/mol, while the lower limit rises by 18–21 J/mol. The [sensitivity calculations](../results/transfer_sensitivity.csv) separate the effects of the first transfer composition and the earlier thermal arrests. The widths describe variation among admissible calculations. They carry no probability interpretation.

[Table 1b](../results/fixed_profile.csv) keeps one complete enthalpy curve throughout. The demonstrated temperature separation falls from 8.06 K to 4.79 K when the local entropy is fixed. Adding its curvature leaves the separation unchanged to the reported precision. The [earlier pairs](../results/slope.csv) in Table S18 illustrate the role of the chosen curve. All three [mixture residuals](../results/transfer_residuals.csv) for A and B lie close to the allowed limits. [Table S19](../results/heat_comparison.csv) distinguishes the first event from complete melting at 59.5 mol% LiCl.

**Effect of the calorimetric references.** With all fourteen feeds, two reconstructions using different pure-salt transfers differ by 1.043 kJ/mol in their enthalpy of mixing at 58.2 mol% LiCl. Almost all that difference comes from the transfers. Requiring identical pure references bounds the difference below 0.139 kJ/mol. This calculation assumes pure terminal crystals, the reported last crystals, exact compositions, ±2 K for each event, zero excess heat capacity and dimensionless curvature variation limits of 12 on both fields.

The [sensitivity calculations](../results/saturation.csv) for Table S17 repeat the comparison after shifting the pure melting points, reducing changes in curvature slope, or allocating 0.10 K of the tolerance to a common thermometer offset. The two outcomes persist in these examples. Allocating 0.25 K to the common offset with 1.75 K per reading makes the joint assumptions incompatible ([calculation](../results/temperature_offset.csv)). These allocations are hypothetical.

The full series with both melting events and shared references gives eutectic fusion heats of 15.634–16.951 kJ/mol, above historical estimates. Allowing a modest excess heat capacity can remove the [activity separation](../paper/figureS4.pdf) in a separate final-melting comparison. The pure endpoints and a later independent onset still disagree. [Consistency review](CONSISTENCY.md) · [Revision notes](MATCHED.md) describe the alternatives, tests and remaining uncertainties.

**With final melting alone, a liquidus can be reproduced by two very different descriptions of mixing.** At the unmeasured composition of 58.2 mol% LiCl two other stable Gibbs energies give liquidus temperatures within 0.034 K of each other. Their enthalpies of mixing differ by 0.63 kJ/mol. Near melting the difference in excess entropy almost cancels the enthalpy difference. At 900 K the two descriptions predict KCl activities of 0.2280 and 0.2136.

See [the thermodynamic comparison](../paper/figure3.pdf), [the partial entropy test](../paper/figureS3.pdf) and [the equilibrium calculations](../src/saltbounds/activities.py). The article separates observations from assumptions about heat of mixing, crystal composition and temperature dependence.

## Earlier calculations and transfer to other data

The original fixed-heat calculation uses only the thirteen other final readings. Two stable Gibbs energies agree with those thirteen measurements and predict liquidus temperatures 21.81 K apart. At 830 K one predicts a fully liquid binary melt and the other predicts 2.11 mol% solid KCl. [Figure S2](../paper/figureS2.pdf) compares these predictions with the omitted liquidus interval. On this particular table, seven well-chosen inputs can suffice for the other seven feeds.

![A stable reconstruction, observed errors and conditional allowances](../history/research-cycles/frontiers/design.png)

The original minimum-count result assumes a stable homogeneous liquid, pure terminal solids, ordinary melting, fixed pure standards, the specified mixing heat, exact feeds, bounded ±2 K measurement errors and a Lipschitz ceiling of 24 on dimensionless entropy curvature. The design comparison is retrospective. Its bounds are conditional on the values actually recorded at the selected inputs. No experiments or new molecular dynamics are required to repeat the calculation.

| Evaluation | Points | RMS (K) | Worst (K) | Absolute error <10 K |
|---|---:|---:|---:|---:|
| Seven withheld, variable heat, both events and input labels | 7 | 2.60 | 4.50 | 7 |
| Seven withheld, fixed heat and final melting alone | 7 | 2.53 | 3.55 | 7 |
| Same series, one withheld at a time | 14 | 3.21 | 5.81 | 14 |
| Transfer from the selected seven to historical markers | 21 | 10.26 | 27.54 | 15 |
| Study 38 on the separate historical panel | 391 | 15.16 | 60.31 | 245 |
| Project Sangster–Pelton on the same panel | 391 | 18.26 | 97.94 | 256 |

With variable heat and shared transfers the selected seven final readings alone lose the 10 K guarantee. Adding the earlier events and primary labels at those seven feeds gives a largest allowance of 8.55 K. The minimum count was established for fixed heat alone.

Only three of the seven fixed-heat midpoint estimates fall within the stated ±2 K width. Both pure standards miss that width. The 391-record benchmark mixes event types. No compact equation met the pointwise target across the project. The many numerical variables used to certify existence and exclusion are outside the compact equation competition. These calculations do not establish operating limits for nuclear or other equipment.
