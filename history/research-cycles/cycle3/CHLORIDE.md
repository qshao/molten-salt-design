# What NaCl–RbCl can teach us

**Result.** A molecular entropy penalty can replace most of the old binary discrepancy. It predicts all ten historical temperatures to better than 7.22 K, yet misses four of 15 newer upper readings. A reconstructed modern assessment also misses three. The two systems containing this binary at higher order are too few to establish transfer.

[Design](CHLORIDE_DESIGN.md) · [Calculation](nacl42.py) · [Thermal records](results/chloride_events.csv) · [All source comparisons](results/chloride_stats.csv) · [Three-measurement consistency test](CONSISTENCY.md)

## Trace and units audit

Use [Kang et al., 2022](https://doi.org/10.3390/ma15186411), [Table 1 transcription](../../mathematical-thermodynamics/overlap36/inputs/kang.csv) and [source record](../../mathematical-thermodynamics/overlap36/sources.md). The pressure in Table 1 is 96,994 Pa. Heating and cooling at 10 K/min on the second cycle share a preparation. The authors flag one heating result and four low-transition readings, preserved with stars. No numerical experimental widths were supplied. Figure 6h has a sharp feature around 621 °C before a broad shoulder around 652 °C on heating at 78.6 mol% RbCl. On the image the relevant x scale is approximately 80–720 px for 450–800 °C. The earlier sharp feature is near 392 px and the shoulder near 450–454 px. The cooling feature is near 444 px. Keep the reported 652.0 and 647.8 °C. The redrawn trace has no baseline construction justifying reassignment. The 52.5 and 57.0% heating liquidus readings are absent. The authors discuss overlapping peaks. At 40.7 and around 67.7% they report interference on heating.

[Figure 7 comparison](results/chloride_history.csv) finds the eight clearly resolved historical liquidus symbols within 0.0021 in mole fraction and 2.16 K of the existing readings. The first is obscured. The figure reuses [Pelton and Flengas, 1970](https://doi.org/10.1139/v70-582). The historical group consists of nine digitized readings plus the 0.56, 823.15 K invariant. These are distinct from 15 usable upper DSC entries at ten feeds.

[Manual symbol ledger](results/chloride_symbols.csv) uses pixel positions from the top left. The [reader](chloride_source42.py) records the four frame edges and scale. Figure 8 labels the ordinate kJ/mol, with the central square near −847 on that scale. [Sangster and Pelton, p.523, Eq.57](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=16) give the corresponding equation in J/mol, predicting −847.375 J/mol. Both refer to [Hersh and Kleppa, 1965](https://doi.org/10.1063/1.1696115). Reading the numeric values as J/mol agrees with all 19 markers within the four-pixel sensitivity of that historical equation. Reading the label literally gives an RMS discrepancy of about 634 kJ/mol. Both conversions are in the [output](results/chloride_caloric.csv). The 19 nearly equally spaced symbols appear consistent with a smooth evaluated curve and provide no evidence for 19 independent measurements. Figure 9 has six [Topor and Topor, 1971](https://doi.org/10.1051/jcp/1971681464) activity symbols. We used the 2022 redraws. Original instrument records and the original uncertainties have not been recovered. Four pixels horizontally and vertically is a sensitivity test.

The archives are the [PMC supplementary publishing files](https://pmc-oa-opendata.s3.amazonaws.com/PMC9503720.1/materials-15-06411-g006b.jpg), replacing the suffix after g by 006b, 007, 008 or 009. Images credited to Kang et al. under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). SHA256 digests in that order are

    f3bd1d1ee4cd12ecfe4952c793aa01387913fc6556eb5d878d45c64a214a6e0a
    66ee6913a081f80ed5dcf3d7506bc8443c9bd1d1edf27e8e9afe6a77ed97d55c
    f8b292139b4bba109ec2391be7b516f56107ad8844f1448544fa455aeabb0e2b
    82b9f8f9a27b14fbd63aa0ee6e5786ee1905ad425b93fc88e5c952648ba745de

## Independent reference-state check

[Table 2 in Kang et al.](https://www.mdpi.com/1996-1944/15/18/6411#table_body_display_materials-15-06411-t002) prints the liquid NaCl heat capacity as 77.7638 + 0.0075312 T below 1500 K. For a + bT and reference temperature t₀ the thermal addition to H₀ − TS₀ is a[T−t₀−T ln(T/t₀)] − b(T−t₀)²/2. Direct calculation from Table 2 gives a pure melting point of 949.79 K, inconsistent with the pure DSC and diagram. [Materials Transactions 46, 1348, Table 3](https://www.jstage.jst.go.jp/article/matertrans/46/6/46_6_1348/_pdf#page=3) lists the identical constants for NaCl(l) with a negative slope. That gives 1073.80 K, within 0.05 K of the archived standard. The RbCl value is 993.00 K. This is strong evidence of a printed sign discrepancy. It does not establish which version was used in the original software. [All three calculations](results/chloride_standard.csv) are separate. All main comparisons use unchanged project anchors.

## Quasichemical comparator

Write c for NaCl fraction, r=1−c, v for half the unlike pair fraction and A=c−v, B=r−v for the two like fractions. For equal effective coordination Z use the [Pelton et al. binary formulation](https://users.encs.concordia.ca/~tmg/images/3/3a/Modified_Quasichemical_Model-part_1.pdf#page=1). At a fixed composition minimize

    gᴱ = (Z/2){RT[A ln(A/c²) + B ln(B/r²) + 2v ln(v/cr)] + v Δg}
    Δg = −1137.35 + 1.11 T + (−34.22−0.75 T) A + (55.08+0.42 T) B.

Use the full derivative of Δg with respect to v. The second derivative of the expression inside braces is RT(2/v+1/A+1/B)−2(20.86−0.33 T), positive over the range. Composition and temperature second derivatives include the relaxation of v by a Schur complement. The equal-coordination choice is an inference. Z=6 matches the measured heat scale and published phase diagram. Z=4 and 12 give about −565 and −1695 J/mol at c=.5, 1083.15 K. We make no claim of access to the author's software.

For solid α the external penalty per mole of RbCl substitution is 31078.51 J. For β use y(1−y)(11602.78+90734.39y) J/mol for NaCl fraction y. Both include ideal mixing. We confine terminal branches to 40% solute and also test the original 2% and 7% caps. The original solids use 31027 and 18325 J/mol Henrian penalties. With external solids, archived anchors and Z=6 the common tangent gives r=.56720 and T=823.388 K against the published .567 and 823.35 K. Using the negative slope from the other source gives 823.361 K. Literal Table 2 gives 788.428 K. This reproduction check is more discriminating than matching one DSC peak.

At 515 °C the external and current [solid solubilities](results/chloride_solubility.csv) of NaCl in β are 5.37 and 6.05 mol%, respectively, compared with the 6% interdiffusion result quoted by Kang. In α the respective RbCl fractions are 0.800 and 0.825 mol% against 0.8%. Keep both descriptions in sensitivity analyses. The independent data do not clearly favor replacing both solids.

## Results and molecular interpretation

The [fixed triplet loss test](CHLORIDE_DESIGN.md) selects R3b by smallest historical maximum. This removes half of the orientations for a triplet containing one Na and two Rb and conserves the mean composition. The three sites, six statistical orientations, loss count, direction and balance switch are structural choices. The heat has two published coefficients. The effective entropy at equimolar composition is −0.597 J/(mol K), compared with −0.825 for SP, −0.769 for MQ6 and −0.089 for Study 38 at 1083.15 K. The fitted historical heat already favors SP and R3b. The ordering of the entropy effects is a testable hypothesis.

| Liquid and solids | Old RMS / worst, K | Old passes /10 | New RMS / worst, K | New passes /15 | Onsets within 10 K /16 |
|---|---:|---:|---:|---:|---:|
| 38, current |14.19 / 31.12|7|13.33 / 24.41|9|0|
| 38, Kang |10.28 / 23.83|8|11.17 / 24.43|9|1|
| SP, current |1.66 / 3.26|10|8.91 / 21.93|12|16|
| R3b, current |4.42 / 7.21|10|11.37 / 26.17|11|9|
| R3b, Kang |4.01 / 6.04|10|10.57 / 26.19|11|13|
| MQ6, current |4.33 / 7.67|10|8.58 / 17.52|11|15|
| MQ6, Kang |2.03 / 4.03|10|7.56 / 17.32|12|16|

The last column compares each calculated invariant temperature with the unstarred [solidus readings](results/chloride_onset.csv), from both protocols, with all included feeds between the two terminal compositions. The upper readings of Kang entered their assessment. They are later than SP and held out of the historical choice of R3b, though we knew the pattern of failures before designing the family. Results are retrospective.

At .786 the R3b liquid changes the two errors from −23.20/−19.00 K to −8.28/−4.08 K. The published liquid with updated solids gives −4.29/−0.09 K. With the original solids its pair becomes −11.76/−7.56 K. Thus the solid affects the decision. Near the opposite branch, at .525, changing only solids moves the predicted temperature by <0.02 K. The newer assessment still falls 17.32 K low. Its other two misses are .407 and .570. All three have cooling-only upper values. A simple supercooling correction raising their inferred equilibrium temperatures would increase the discrepancy.

[Heat RMS against the interpreted axis](results/chloride_other.csv) is 148 J/mol for Study 38, 1.64 for SP and R3b and 2.07 for MQ6. NaCl activity RMS is .0218, .0205, .0215 and .0195 respectively. The digitized six-point mean absolute relative error for MQ6 is about 2.03%, different from 2.86% reported. This prevents claiming exact reproduction of the activity evaluation. The extracted symbols and reconstructed liquid may both contribute.

[275 derivative checks](results/chloride_derivatives.csv) cover the binary and both descendants. On five isotherms with 121 compositions the [minimum curvature](results/chloride_curvature.csv) over 25 laws exceeds .71 of ideal. [All 50 sampled liquidus curves](results/chloride_shapes.csv) have one turn and one branch change. The [binary substitutions](results/chloride_scores.csv) propagate through the same symmetric embedding as cycle 2. With common solids, R3b lowers ledger RMS from 15.16 to 14.95 K but the two descendant RMS values combined worsen from 16.89 to 16.94 K. Its [numerical score](results/chloride_numerical.csv) is 18.72 K RMS, 53.37 K maximum. MQ6 lowers ledger RMS to 14.86 K and the descendant RMS to 13.62 K. Its numerical panel RMS is 17.93 K. All substitutions leave the worst ledger error at 60.31 K. The hybrid includes the original ten liquid choices and additional binary inputs. It is an over-budget diagnostic, ineligible for promotion. The binary itself is compact.

**Decision.** A shared loss of local configurations has the right scale for the Rb-rich branch. There is no evidence for adopting that molecular state count as a universal mechanism. Seek the original activity uncertainties and independent last-melting evidence on the Na-rich side before increasing its complexity.
