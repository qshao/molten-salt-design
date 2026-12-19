# Liquid vibrational entropy and FLiNaK activities

Start with [entropy.pdf](entropy.pdf). This archive builds on the [coordination analysis](coordination_readme.md) and [matched-composition study](matched_readme.md). Software versions and base data are documented there and in [sources.md](sources.md). No new simulations are involved.

From the extracted package root with Python assertions on, run

~~~bash
cd ordering
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1
python vibration.py
python activity_audit.py
python entropy_plot.py
pdflatex -halt-on-error entropy.tex
pdflatex -halt-on-error entropy.tex
~~~

The archived coordination_scores.csv supplies parameters for 17 previous cases. To regenerate those inputs, run coordination.py first. The three modules in the parent folder must stay in place.

## Spectral experiment

The [infrared review, Tables 3 and 5](https://www.osti.gov/servlets/purl/2310922#page=39) tabulates V35, V39, V46 and V51. Use leading pure features 17.75 and 36.75 micrometers for the primary comparison and try shoulders at 20.25 and 33 as sensitivity cases. The first mixed feature is provisionally assigned to Li and the second to K. Swapping them leaves the equimolar average unchanged. The data are from different scans and temperatures and have no known thermodynamic mode weights. Assigning fixed effective oscillator counts is exploratory and comparing alternatives on known data can introduce selection bias.

- vibration_scores.csv gives 30 resolved cases. vibration_unresolved.csv records two missing bounded numerical solutions. m is the assumed ordering multiplicity and n is the assumed number of shifted oscillators per formula unit. The two continuous parameters h and J use kelvin. The shift column is the effective entropy in the ordering equations. At 983 K, Sord, Svib and Sex are the signed ordering, vibrational and total excess entropy. Cvib and Cex denote contributions to isobaric heat capacity. All use J/mol/K.
- The pooled column is an interval prediction. Direct is the effective total slope for the actual drop temperatures and weights. The difference compares 800–850 K with 1025–1075 K. LiK and ANL use K, H1121 and Hfus use J/mol. Turns count slope sign changes on a 1 K grid over 775–1360 K. The endpoints can be maxima. vibration_profiles.csv has curves for the eight primary cases. vibration_classical.csv uses the classical limit in the same calibration.
- The code verifies entropy decomposition, reference conditions, hot calibration, positive excess heat capacity on a grid, and finite differences for derivatives. The eight primary fits also pass binary branch and ternary driving-force grid checks and the inherited Hessian check for 732.9–1100 K. The Hessian calculation uses a bounding box for the reduced thermal terms assuming monotone enthalpy. Positivity of the full spectral heat increment was tested numerically. The stability result is conditional on that check.

## Activity comparison

[Dawar et al. (2024)](https://doi.org/10.1016/j.tca.2024.179675) report component ranges and rounded vapor-pressure fits. Only the published summary and accessible excerpts were verified. No raw pointwise activity data or temperature-dependent uncertainties were available for this comparison. The model composition is the nominal eutectic. The activity ranges are used collectively, without pairing any extrema with particular temperatures or treating them as uncertainty intervals.

- activity_bands.csv compares 17 previous and eight primary models. Within each convention the smallest separation is measured as a natural-log gap between two ranges. A gap of zero denotes overlap. activity_errors.csv gives RMS and worst across the three log gaps plus multiplicative factors. These are descriptive lower bounds on discrepancies for central predictions. They do not measure pointwise residuals.
- activity_cycle.csv uses the 732.9 K eutectic and liquid heat capacity from the [2024 assessment](https://doi.org/10.1021/acsaem.4c00321), solid heat capacities from NIST [LiF](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7789244&Table=on&Type=JANAFS), [NaF](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7681494&Mask=F) and [KF](https://webbook.nist.gov/cgi/inchi?ID=C7789233&Table=on&Type=JANAFS), and the inherited fusion functions for activity conversion. This mixes independent reference sources as a sensitivity calculation. A separate numerical integration against the original inverse-square derivatives checks the identity internally. The composition-weighted log is always expressed relative to pure solids. Standard denotes how the published activities are interpreted. A solid solution correction uses the inherited substitution energies. The pure approximation drops it. Min_fusion is the required latent heat at fixed Cp. Min_Cp_diff uses the assessed fusion heat instead. The Cp weighting kernel is 1/u minus 1/T. Factor compares the calculated geometric mean to the largest permitted published mean. The 10 percent perturbation is illustrative.
- pressure_check.csv uses rounded log pressure coefficients and treats the monomer pressure ratio as the activity relative to pure solid LiF. H is a partial molar enthalpy difference in J/mol. The scale combines the two slope errors as independent quantities. Species assignment, fit ranges, changing composition, transport or instrumental effects and correlated pressure errors could affect this interpretation. With incomplete information this is a consistency screen. No values from these measurements were fitted.
