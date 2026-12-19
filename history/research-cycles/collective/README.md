# New data and the collective response of molten halides

[Previous results](../CYCLES1012.md) · [Source and measurement notes](SOURCES.md) · [Derivation and next experiments](PHYSICS.md) · [Figure PDF](results/comparison.pdf)

**Decision.** Keep Study 38 as the reference. The best use of additional data is to test the predicted changes in chemical potential, enthalpy and volume together. I found useful supporting measurements but no new independently verified liquidus or neutral activity at the two disputed NaF–KF–CsF compositions. The original [391 temperatures](../cycle12/results/scores.csv) remain unchanged at 15.16 K RMS, 17.97 K equal-system RMS, 60.31 K maximum and 245 strict passes. The target is still every eligible absolute error below 10 K. The incompatible 108/120 pair still puts a 15.55 K lower bound on peak error at the printed common feed if both are the same boundary.

![Heat-capacity sources and required signs of the two maximum precipitation drives](results/comparison.png)

## What the additional measurements change

**The definition of a thermal event matters at our target scale.** I extracted six scans per salt from group 135 in [Munro et al., ACS supporting data](https://doi.org/10.1021/acs.jced.5c00421.s001). For FLiNaK the mean heating onset and endpoint were 727.87 and 749.07 K. Their difference ranged from 19.9 to 22.3 K. For NaCl–KCl they were 925.72 and 939.87 K, with spans of 13.6–14.7 K. These are finite-rate scan spans. They cannot measure the equilibrium melting interval or serve as error bars. One pair of chloride flow traces is duplicated.

At nominal FLiNaK composition Study 38 predicts final melting at 731.11 K. Using the group assay as a scenario gives 747.55 K, a 16.45 K increase. SP moves from 751.91 to 752.44 K. Both chloride predictions move less than 0.001 K for their much smaller assay shift. The assay and scan need not be from the same aliquot. The [authors, Tables 12–14 and discussion](https://vtechworks.lib.vt.edu/server/api/core/bitstreams/0ee04b86-4ac5-44d7-badc-d8e1f15409c2/content#page=16) report elevated oxygen for group 135 fluoride and discuss possible packaging damage. This example cannot resolve the 96.47 K discrepancy in another system. [Scans](inputs/scans135.csv) · [Predictions](results/events.csv)

**The preferred heat-capacity model depends on the source.** Nominal feeds, pure liquid references at their own melting temperatures, total specific heat in J g⁻¹ K⁻¹. The observed column is a trapezoidal temperature average. Errors are RMS / maximum absolute difference from the run mean on the listed grid.

| Salt and series | °C | Grid points | Observed | Study 38 | Project SP |
|---|---:|---:|---:|---:|---:|
| FLiNaK 135 | 490–711 | 95 | 1.777 | 0.053 / 0.079 | 0.129 / 0.170 |
| FLiNaK 135 interpolated | 600–700 | 5 | 1.757 | 0.063 / 0.075 | 0.106 / 0.119 |
| FLiNaK [Argonne 2020, Table 9](https://publications.anl.gov/anlpubs/2020/12/164486.pdf#page=20) | 600–700 | 5 | 1.499 | 0.317 / 0.327 | 0.149 / 0.157 |
| NaCl–KCl 135 | 678–736 | 24 | 1.160 | 0.077 / 0.101 | 0.078 / 0.102 |

The matched FLiNaK source difference is 0.258 versus 0.168 between models. The 135 run averages span 1.697–1.782, and Argonne's two averages span 1.498–1.501. Composition, instrument, baseline, material handling and calibration remain confounded. Do not average away the discrepancy. The chloride predictions are effectively indistinguishable on this scale. [Run integrals](results/runs.csv) · [All baseline and temperature sensitivities](results/cp.csv)

The group's FLiNaK workbook averages four runs but calculates the population SD from the first three in all 106 rows. Including all four raises the count of Study 38 predictions within one run SD from 17 to 31 of 95 on the screened grid. This is a repeatability check only. The 136 temperatures across both salts come from seven correlated curves. They cannot be used as 136 independent measurements.

**A second check favors the stronger FLiNaK mixing enthalpy.** The [same supplement](https://doi.org/10.1021/acs.jced.5c00421.s001) reports three useful fusion comparisons. The calculated quantities are isothermal full solid-to-liquid enthalpy differences at the reported onset for nominal feeds. Finite-rate peak integration may span a different path.

| Salt and group | Reported J/g | Study 38 | Project SP |
|---|---:|---:|---:|
| FLiNaK 137 | 374 ± 64 | 438.2 | 501.7 |
| FLiNaK 171, ORNL subset | 370 ± 80 | 439.1 | 502.2 |
| NaCl–KCl 137 | 312 ± 66 | 306.8 | 306.0 |

Study 38 is marginally above the first printed upper edge and inside the second. The two widths differ in provenance. At the chloride onset the calculated solid mixing contribution is 79.6 J/g, larger than the magnitude of either liquid mixing enthalpy, about 8 J/g. Ignoring solid mixing would introduce a large bias. [Decomposition and numerical sensitivity](results/fusion.csv)

**Volume gives a weak independent test.** Six binary isotherms give 33 interior excess volumes. Twenty-eight signs survive perturbing densities by the tabulated scales plus rounding. Only four survive a separate ±1% stress on each density. Even the two pure LiF entries at 1300 K differ by 4.75% relative to the smaller value. Flag the isolated large fluoride excursions for source checks before interpreting packing. See [Janz fluoride tables](https://srd.nist.gov/JPCRD/jpcrd41.pdf#page=59), [chloride tables](https://srd.nist.gov/JPCRD/jpcrd71.pdf#page=136) and [derived volumes](results/volume.csv). A [solid chloride series](https://www.mdpi.com/2673-7264/3/1/7) adds 17 heat capacities, discussed in the source notes.

## Implications for molecular physics

I tested four versions of competition for a fixed population of favorable halide environments. The full term improves the low-temperature sign but makes the high-temperature failure worse. Removing all effects already representable by the chosen binary extension leaves at most 1.02 J/mol of extra NaF contrast in magnitude against a fixed-thermal-response deficit of 1863 J/mol. Recalculating the thermal response still leaves at least 1562 J/mol over all four tests. None passes the two necessary signs or fixes the Rb-rich problem. [Drive and derivative results](results/capacity.csv)

The [mathematical result](PHYSICS.md) explains this failure and specifies what to try next. A purely convex correction anchored at the pure salts can only lower chemical potentials. If NaF is last at 751, the mechanism must raise its chemical potential there while lowering it at 15. The leading hypothesis is a constrained local allocation coupled to a relaxing collective strain, with an independent caloric and volume test. A competing hypothesis is a different coexisting solid or event. Distinguish them before broad symbolic selection.

## Reproduction

From this directory in the project checkout, run the following with the same scientific Python environment as cycles 10–12. NumPy, SciPy, pandas and Matplotlib are needed. The optional extraction uses openpyxl. The archive hash and download are in [SOURCES.md](SOURCES.md).

~~~sh
# Optional, with the original supplement available
python extract.py /path/to/je5c00421_si_001.zip
# Use checked-in numerical inputs
bash replay.sh
~~~

The scripts import the frozen models from earlier cycles. The tests cover data dimensions, derivative identities, pure and binary limits, clone invariance, selected stability points, enthalpy quadrature and reported conclusions. No parameters were fitted or new atomistic simulations performed. These are diagnostic additions to the archived parent. They stop at failed necessary conditions, so there is no new 391-row ranking, continuous stability certificate or withheld validation claim.
