# Local fields and collective response in molten fluorides

[Read the 19-page report](report.pdf) · [Equations and LaTeX source](report.tex) · [Input ledger](sources.md) · [Main comparison](results/central.csv) · [Ten-coefficient sensitivity](results/motif_ranges.csv)

The subject is liquid LiF–KF and its extension to LiF–NaF–KF. The underlying physical assumptions are monovalent salts, ideal cation mixing, a shared relaxation coordinate, a statistical ensemble of local distortions and the stated solid references. The functions are reduced thermodynamic models. Parameters come from existing calorimetry, assessed equilibria and structural or optical information. No new quantum calculation or molecular simulation was run. These models have no engineering qualification.

## Results to use first

- **Two states with infrared shifts** is the primary multi-property candidate. Its equimolar LiF–KF mean excess heat over 884–1083 K is 7.75 J/mol/K. With the single ternary entropy coefficient its eutectic fusion heat is 18.067 kJ/mol. Across 441 choices of the two hot inputs it meets both heat comparisons and the published fusion interval throughout. It misses three of the nine 1121 K mixing-enthalpy scales at the central inputs.
- **Continuous orientation** provides the simpler explanation of thermal ordering. It has a decreasing excess heat throughout the studied interval, while the two-state alternative peaks near 1020 K. Its central LiF–KF liquidus RMS and maximum errors are 3.56 and 7.71 K, with seven of nine mixing-enthalpy points within their scales. The phase markers have no pointwise experimental bars.
- **Inverse-square heat** with the new composition factor gives the smallest central phase RMS and worst errors among these choices, 3.33 and 6.57 K, but misses the pooled heat-capacity scale at central inputs. The previous project inverse-square comparison used the assessed binary shape and gave 6.22 and 10.08 K.
- **One ternary entropy coefficient** replaces a three-coefficient diagnostic. It leaves all binaries and fixed-composition liquid enthalpies unchanged. Its powers were selected after examining the phase evidence. The apparent 1 Li, 1 Na, 3 K preference is a count pattern in a statistical approximation. There is no direct evidence here of a bound species with that stoichiometry.

### Why two fusion numbers appear in the report

The overview compares thermal laws at the same **imposed** composition and temperature. The ten-coefficient model on PDF page 11 fixes the assessed temperature and **solves** for the composition. The table separates these calculations. A pass requires agreement with the direct binary heat-capacity slope, the related pooled excess correlation and the experimental ternary fusion interval. The last column additionally requires agreement with the tentative batch endpoint.

| Thermal model | Imposed fusion, kJ/mol | Solved fusion, kJ/mol | Imposed passes | Solved passes | Solved with endpoint |
|---|---:|---:|---:|---:|---:|
| Two states with infrared shifts | 18.076 | 18.067 | 441 | 441 | 266 |
| Continuous orientation | 18.060 | 18.052 | 149 | 140 | 130 |

Each column of counts uses the same 441 scenarios. These are sensitivity tests on two hot calorimetric inputs. They do not cover all sources of uncertainty or give pass probabilities. The experimental comparisons are described in the [input ledger](sources.md).

## Use the two calculators

Python 3 alone is enough for these examples. Run from this directory.

```bash
python3 predict.py 0.5 1000 --model rotor
python3 predict.py 0.5 1000 --model mean
python3 flinak.py 0.465 0.115 0.420 1000 --model mean
python3 flinak.py 0.479 0.116 0.405 1000 --model rotor
```

The binary input is the LiF mole fraction followed by temperature in kelvin. The ternary order is LiF, NaF, KF, then kelvin. The calculator names are `mean` for two states plus infrared shifts and `rotor` for the continuous projection. Use strictly positive mole fractions and 732.9–1360 K. Liquid values below the liquidus represent a metastable extension. The binary calculator returns liquid quantities only. Use the ternary calculator for three-component liquidus estimates. The liquidus solver brackets the highest solid driving force using the specified three solids. It has been checked at the near-eutectic reference compositions. Applying it far outside those compositions adds unquantified model uncertainty.

The nominal mixture with `mean` gives a liquidus near 734.60 K, liquid excess enthalpy −5217 J/mol and total heat capacity 75.13 J/mol/K at 1000 K. A value at the nominal composition differs from the model's eutectic minimum at its own composition. Exposed log activities use the pure liquid standards. The binary mean projection describes the conditional local mode.

The two principal binary functions have four adjustable constants each, including one composition asymmetry. The ten liquid interaction constants in the ternary are counted in the report. The binary asymmetry and the ternary weight exponent are the same degree of freedom. Fixed optical wavelengths, coordination numbers, solid phases and pure thermochemical reference functions are external information. The model class, oscillator count and count vector are additional structural choices. The three-coefficient diagnostic exceeds ten if combined with all binary constants and is excluded from the recommended calculators.

## Reproduce everything

Keep this directory beside the three parent Python files and the inherited `ordering/` folder. The ZIP preserves those paths. In an extracted ZIP, the command `sha256sum --check --quiet SHA256SUMS` verifies the supplied files before regeneration. Reproduction requires Python, NumPy, SciPy, SymPy, mpmath, Matplotlib and, for the report, pdfLaTeX with Latin Modern and the packages in the preamble. Tested with Python 3.13.11, NumPy 2.5.0, SciPy 1.18.0, SymPy 1.14.0, Matplotlib 3.11.0 and TeX Live 2023. The stated package minima in requirements.txt are guidance. Other versions may change root-finding and the last numerical digits.

```bash
bash run.sh
# With no TeX installation, regenerate the numerical results and figures only.
bash run.sh --no-tex
# Run just the verification suite against the available results.
OPENBLAS_NUM_THREADS=1 python3 verify.py
# Recreate the distributable ZIP one directory above this folder.
python3 archive.py
```

The full script writes results in place. Several short sweeps use six or seven CPU processes. No network, GPU, specialist databases or external executables are needed for the numerical work. The inherited hot interpolation file is supplied. The verification script reconstructs both central interpolation levels and their scales from the digitized points. Older workflows described in the inherited notes are not required.

## Read the results

Energies use J/mol, heat capacities use J/mol/K unless explicitly given as specific heat, temperatures use K, and phase residuals are predicted minus reference. RMS is unweighted across all available central observations. Worst is the maximum absolute residual. Counts within a scale use only points with legible bars. Missing values can indicate an unobserved error bar, a missing numerical root, an inapplicable parameter or the absence of a crossing. An infinite negative upper bound in the shell screening output means the chosen constraints have no feasible bin.

| Question | Start with these files in results/ |
|---|---|
| Which molecular model performs best? | central.csv, binary_initial.csv, previous.csv, paired.csv, rotor_summary.csv |
| How do the curves and individual residuals look? | curves.csv, phase_curves.csv, rotor_phase.csv, contact_residuals.csv, rotor_points.csv |
| How strong is the evidence against fixed-shell induction? | induction.csv, entropy_bounds.csv, symmetry.csv, direct_bounds.csv |
| What happens when contacts are shared or rearrange? | anneal.csv, bridge_screen.csv, stationary.csv, graphs.csv, orient.csv |
| Can the Gaussian model or a whole class of shapes work? | walk.csv, fusion_ceiling.csv, fusion_match.csv, fusion_repeat.csv |
| Is the eutectic a prediction? | ternary.csv, motifs.csv, motif_grid.csv, motif_ranges.csv, alternatives.csv, direction.csv |
| Does the result transfer to other salts? | third_binary.csv, triangle.csv, alkali_scores.csv, heavy_scores.csv, crossing.csv |
| Are the curves thermodynamically stable? | shape_proof.csv, phase_margins.csv, ternary_margins.csv, convex.csv |
| What could separate the mechanisms? | four_bound.csv, four_values.csv, separation.csv, separation_weights.csv |

In central.csv and stress.csv, `free` means binary terms alone, and `fixed` or `anchored` uses three imposed coexistence conditions. The production candidate with one ternary term has its own tables in motif_grid.csv and motif_ranges.csv. The new equilibrium and phase columns in these tables refer to the model's own eutectic. The `ANL` column refers to the mean batch composition. Database errors compare seven calculations at reported assays. The `joint` counts in motif_ranges.csv additionally require consistency with the tentative finite-rate endpoint. The older `fusion_match.csv` joint comparison has no endpoint requirement.

The symbols `tree3`, `tree8`, `graph8` denote binary-spin networks with three neighbors and zero shifted modes, eight and one, or eight and two. `star8` uses the mixed-shell distortion model only for the equimolar spectrum, then applies the reduced binary law. The explicitly shared-cation calculations are in bridge_screen.csv. `rotor8` couples the longitudinal projections of continuous local orientations on a degree-eight graph. The degree zero code in network.py and orient.py denotes the infinite-range mean field. In walk.py zero denotes the many-vector Gaussian limit. Input indices 0 through 20 denote offsets of −1 through +1 scale, with 10 central.

The stability calculations distinguish exact rational polynomial coefficient enclosures, numerical interval arithmetic for the two central curves, continuous floating-point parameter screening and sampled checks on more elaborate models. A converged stationarity equation alone does not establish a global minimum. The grid counts are scenario counts, without probability weights. No claim of a universal microscopic mechanism follows from them.

## A two-temperature test

Run `python3 heat_difference.py` against the supplied results. For equimolar liquid LiF–KF compare excess heat capacity at 950 K minus that at 800 K. The orientation model gives −2.18 J/mol/K centrally (−2.47 to −1.11 over 441 cases). Two states with infrared shifts gives +1.63 (+0.68 to +2.10). With the constant pure heat capacities used here the same difference applies to total heat capacity. In an experiment subtract any temperature dependence of the pure baseline.

The gap between these modeled ranges is 1.79 J/mol/K. Each range expands by twice the per-temperature absolute error bound. Bounds below 0.44 J/mol/K per temperature would therefore preserve separation on this grid. This is an exploratory comparison of two specified models. Other mechanisms or temperature-dependent calibration errors could change the inference. The four-temperature enthalpy test in the report addresses different nuisance terms and includes a continuous parameter search.
