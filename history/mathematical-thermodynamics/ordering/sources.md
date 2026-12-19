# Reproducing the LiF–KF and LiF–NaF comparison

Run from this directory with Python 3, NumPy, SciPy, SymPy and Matplotlib. Keep the three reference modules in the parent directory. The numerical work needs no network or simulations.

```bash
python joint_test.py
python checks.py
python plot.py
pdflatex joint_report.tex
pdflatex joint_report.tex
```

## Data provenance

* [E. Capelli, TU Delft, chapter 3, Table 3.2 and Figure 3.3](https://repository.tudelft.nl/file/File_dcb1131a-b8be-480e-bfb6-500c1d149012?preview=1#page=43). Downloaded PDF SHA256 `ee06d51d984a75805a123912f51fc03f8c3ca7e48239b6518e449c73d826eeb3`. The 1121 K data in thermal_pairs.py match Table 3.2. DSC with a fusion subtraction gives an effective liquid mixing enthalpy near the pure melting temperatures. Its reference involves a slight extrapolation for KF. The 1176 and 1360 K data are from [Hong and Kleppa 1976](https://doi.org/10.1016/0021-9614(76)90147-6) as replotted by Capelli. We could read the plot, but did not have the original numerical tables. The two series used direct mixing. Legend directions are downward triangles at 1176 K, upward at 1360 K. Omit pure endpoints. 13 bars could be read, 3 have overlapping symbols. These half-widths have no assumed coverage probability.
* [J. Sangster and A. D. Pelton 1987](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=7), PDF SHA256 `0ba2ff653f71853467e56b408154806ef58ccce195b991d661de8058a55a5db3`. Holm symbols in Fig. 1 and Aukrust et al. symbols in Fig. 2, printed pp. 514–515. The NaF fraction near 0.40 is included. The marker on the 492 °C line near LiF fraction 0.52 is excluded as ambiguous. The underlying reference uses these and Hong–Kleppa data. The comparisons are retrospective consistency checks. No experimental error bars are printed for the liquidus symbols. The authors' estimated diagram accuracy is not a measurement uncertainty.
* [Beilmann dissertation](https://archiv.ub.uni-heidelberg.de/volltextserver/15187/1/Thermodynamic%20investigation%20of%20fluoride%20salts%20for%20nuclear%20energy%20production.pdf#page=57), Eqs. 3.6 and 3.9, Table 3.6 and [article](https://doi.org/10.1021/ic302168g). The equimolar 884–1083 K interval is used as an approximation for the published LiF–KF excess correlation which pools three compositions and different temperatures. The individual heat capacities are slopes over reported intervals, approximated with model secants. The comparison adopts pure values from [Ocádiz-Flores et al., Table 4](https://pure.tudelft.nl/ws/portalfiles/portal/71361107/1_s2.0_S0021961419303866_main.pdf#page=4). They differ from Beilmann's own measurements. The raw and fitted values derived from these data are related.
* [Schorne-Pinto et al. 2024](https://doi.org/10.1021/acsaem.4c00321) for the assessed FLiNaK eutectic and fusion enthalpy. [Round robin, Table 12](https://doi.org/10.1021/acs.jced.5c00421) for seven calculated MSTDB-TC liquidus values at reported compositions. [Argonne 2021](https://publications.anl.gov/anlpubs/2021/10/170664.pdf) Tables 1 and A.2 and [Argonne 2025](https://publications.anl.gov/anlpubs/2025/04/195633.pdf) Table 2 for the batch assay and finite-rate endpoint. See parent study for details. Neither the temperature comparison to a database nor a single DSC batch is independent validation.

## Reading the files

Manual coordinates and axis calibration are in observations.py. For the exact crop order, use pdftoppm as indicated in the comments. Axis values are interpolated across the scanned diagram. Coordinates are approximate even where the CSV contains more digits. The reproducibility package omits the original copyrighted PDFs.

* observations.csv contains each reading repeated per model. For mixing, observations, errors and residuals use J/mol. For phase temperatures use K. Blank or nan means unreported or unclear.
* joint_scores.csv gives RMS, maximum absolute difference and counts within reported errors. Denominators are 9, 5 and 8 for enthalpy counts at 1121, 1176 and 1360 K, with RMS over all 9, 7 and 9 points. TNa and TK are LiF–NaF and LiF–KF. Cp_cold and Cp_hot are mean equimolar excess values in J/mol/K. Hfus uses J/mol. The last two Cp values use J/g/K for FLiNaK. DB denotes anchored comparison in K.
* capacities.csv contains the three binary calorimetric comparisons in J/mol/K. scale_test.csv contains coherent shifts of the two direct calorimetry series and the published heat correlation. The last sign affects the ratio test only. The reference enthalpy at 1176 K is fixed in the sensitivity run, isolating the effect of the inferred slope. These are scenarios, not statistical intervals.
* prior uses the 1987 pair terms. previous, previous_LL and previous_HH are earlier fits. constant and hot integrate the low- or high-temperature coefficient from 1176 K. variance is the inverse-square law. noNa removes its LiF–NaF thermal increment. finiteL and finiteH calibrate equal weights with three modes to the hot interval, equalL and equalH to the cold interval. unequal and unequal3 use both central values with one and three effective modes respectively.
