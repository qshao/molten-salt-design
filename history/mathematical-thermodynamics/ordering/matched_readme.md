# Matched-composition calorimetry and cooperative ordering in molten LiF–KF

Start with [the report](matched.pdf). The earlier [joint study](joint_report.pdf) uses a different hot calibration across compositions. The current work uses a local interpolation to the equimolar composition. The study uses literature inputs and mathematical modeling only.

## Reproduction

Keep the three Python reference modules in the parent directory. From the extracted package root run the commands below with Python assertions enabled. Tested on Python 3.13.11, NumPy 2.5.0, SciPy 1.18.0, SymPy 1.14.0 and Matplotlib 3.11.0. The last two commands rebuild the paper with pdfLaTeX.

```bash
cd ordering
export OPENBLAS_NUM_THREADS=1
export MPLBACKEND=Agg
python matched.py
python cooperative.py
python discrimination.py
pdflatex -halt-on-error matched.tex
pdflatex -halt-on-error matched.tex
```

## Inputs and outputs

The nine enthalpy means, standard deviations and replicate counts at mole fraction 0.5 in matched.py come from [Beilmann, Table 3.3](https://archiv.ub.uni-heidelberg.de/volltextserver/15187/1/Thermodynamic%20investigation%20of%20fluoride%20salts%20for%20nuclear%20energy%20production.pdf#page=57). See [sources.md](sources.md) for remaining provenance, digitization, assumptions and earlier scripts. The raw slope and pooled correlation share data. They are alternative inputs.

- matched_hot.csv provides local interpolations of digitized points vs KF mole fraction. matched_ratio.csv compares weighting rules and the statistical thermodynamic bound. The standardized contrast uses a working uncertainty scale with unknown coverage.
- matched_points.csv and matched_models.csv give fitted enthalpy increments after matching the intercept and the residuals after removing a line. matched_design.csv and its figure cover the initial comparison. Bars on the residual plot show SD divided by the square root of n for the original means before detrending.
- mechanisms.csv is the main comparison. Temperatures use K, enthalpies J/mol and molar heat capacities J/mol/K. The two parameters are h and J in kelvin for cooperative models or gap divided by R and dimensionless log weight ratio for two-state models. The inverse-square amplitude equals hot_mean times 1176 times 1360. The suffix is the assumed multiplicity. Low and high equal-weight solutions each use three modes. The pooled target for unequal and cooperative models is 30.63/4 J/mol/K. The raw2 and raw3 variants use the measured slope operator directly. For one mode, weighted1 minimizes the sum of the squared direct slope errors divided by their squared scales, since no exact match was found. Searches start at seven parameter pairs with h from 0.001 to 6000 K and J from 0 to 2500 K. A missing solution is a numerical result, with no claim of impossibility.
- cool and warm in mechanisms.csv and cooperative_scenarios.csv are proposed window means for 800–850 and 1025–1075 K, respectively. difference is cool minus warm. scaled_difference is cool multiplied by (800×850)/(1025×1075), minus warm. The resulting quantity vanishes for an inverse square. DB entries compare against seven database calculations. free means the ternary entropy correction is absent. ANL_K uses the mean batch assay. Temperatures of maxima use a 1 K grid from 775 to 1360 K in mechanism_curves.csv.
- cooperative_scenarios.csv varies both calibration targets by plus or minus one scale with three mode counts. The first solution found is reported, and nan denotes a missing exact fit. These scenarios are sensitivity checks. The Hessian and phase tests apply to the main models in mechanisms.csv.
- matched_checks.csv includes the RMS and worst absolute enthalpy differences after fitting just the intercept, maximum absolute model deviation from its own line, binary heat capacity errors on the published rounded intervals, and ternary mass-specific errors in J/g/K using nominal composition. The effective heat capacity in mechanisms.csv uses the nine actual temperatures and regression weights. discrimination.pdf shows the four central curves and their window differences.

The scripts check root selection, derivative consistency, composition convexity, eutectic anchoring and sampled phase-branch monotonicity. The archive contains the source inputs needed for the calculation. Original publisher PDFs are excluded.
