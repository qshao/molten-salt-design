# Can a coordination model avoid repeated large errors?

**Research note for molten alkali fluorides, 16 December 2026.** Read the [20-page report](report.pdf), [input ledger](sources.md), and [continuous stability proof](certificate.md). The [LaTeX source](report.tex) and numerical results are included. Begin with pages 1–2 for the decision, 7–8 for the proposed change, 9–16 for the failure analysis, and 17–18 for experiments that could distinguish the remaining hypotheses.

## Decision

Carry the anchored mixed field forward for LiF–KF under the same Gibbs construction used for the two sodium pairs. Keep the fixed-count control. The change reduces the number of simultaneous large errors on a 27-comparison panel and improves the LiF–KF phase curve. The enthalpy miss at 9.71 mol% LiF and 1121 K *increases* to 1.465 kJ/mol. Its presence in all 441 cases rules out fixing it by moving within that grid. The low-temperature entropy reference was chosen after examining the phase results. No new liquid parameter was fitted.

The strong evidence concerns the mathematical behavior of this homogeneous liquid. There is insufficient evidence for a unique microscopic mechanism or broadly accurate transfer. Fluctuating count distributions and a frozen distribution give similar scores. The FLiNaK heat data differ by method, activity comparisons depend on the standard state, and the heavy-salt phase discrepancies remain large. This is an exploratory model with no engineering qualification.

## Reproduction

The archive includes the required earlier data and code as siblings of this directory. Keep that structure. The supplied tables are readable without Python. To rerun from inside this directory, use a Python environment with the packages in [requirements.txt](requirements.txt). Tests used Python 3.13.11 on Linux. A PDF rebuild additionally needs pdfLaTeX with the packages named at the top of report.tex. The numerical run uses no network, molecular simulation, GPU or parameter optimizer.

```bash
python -m pip install -r requirements.txt
bash reproduce.sh
```

Use `bash reproduce.sh --no-tex` to regenerate the CSV tables and vector figures and run the tests without compiling the report. The full run takes about a minute on the study machine. It overwrites generated tables and plots, prints a temporary directory for build logs and checks the report for warnings. Keep assertions enabled. With results in place, run `python -m unittest -v` for the 32 tests. These check equilibrium, finite differences, Gibbs–Duhem, pure limits, root and interval calculations, two implementations of scenario thermodynamics, and regression values. The report prose and tables describe the supplied inputs. Changing the data requires revisiting the text.

To regenerate an archive from the study directory run `python bundle.py`. The ZIP is written one directory above this one. From a freshly unpacked archive root run `sha256sum --check --quiet SHA256SUMS` before recalculating. Historical reports and ledgers are included as background. Their references to earlier analyses outside the package are optional.

### Example

```bash
python calculator.py 0.465 0.115 0.420 1000
python calculator.py 0.0971 0 0.9029 1121 --model fixed
python calculator.py 0.0971 0 0.9029 1121 --model anchored_field
```

Inputs are LiF, NaF and KF mole fractions summing to one, then temperature in K, 732.9–1360. The first calculation gives a liquidus of 734.604 K, mixing enthalpy of −5213.00 J/mol and total heat capacity of 75.145 J/mol/K. These are model predictions per mole of formula units. JSON also reports activities relative to pure liquids, partial properties and whether a composition is below the predicted liquidus. In the latter case the output refers only to a continued homogeneous liquid. The calculator does not compute an equilibrium assemblage of several phases.

## Interpreting the comparisons

A scaled residual is prediction minus comparison value divided by that observation's reported or digitized half-width. The widths have different meanings. The screen proposed here requires every group RMS at most one scale, at most one point above 1.5 scales in absolute value, and none above two. It is an exploratory convention. In the 441 paired scenarios, 263 pass for the anchored field versus 70 for the original. The grid perturbs two inherited calorimetric levels and reuses the same observations. It gives no probabilities, coverage guarantees or blind validation. A stricter requirement that every scaled enthalpy error stay within 1.5 widths fails for all 30 × 441 model and scenario combinations. The smallest observed maximum is 1.510, close to this illustrative cutoff. [strict_enthalpy.csv](results/strict_enthalpy.csv) counts overlaps between the two grids once and lists sensitivity to other cutoffs. Some variants have identical enthalpies. These comparisons are dependent.

| Group | What enters |
|---|---|
| H1121, H1176, H1360 | 9, 5 and 8 LiF–KF mixing enthalpies with usable widths. All 25 enter unscaled results. |
| Cp_beil | Three LiF–KF total heat capacities compared with enthalpy secants over the reported intervals. |
| fusion | One ternary fusion comparison. |
| assay | One tentative melting comparison at measured batch composition. |
| LiNa_liquidus, LiK_liquidus, NaK_liquidus | Separate 9, 10 and 7 phase markers in K. Individual widths are unavailable. |

In [balanced.csv](results/balanced.csv), enthalpy, thermochemistry and combined denote 22, 26 and 27 entries respectively. The last adds assay. The historical comparison uses only 25 common entries, the 22 enthalpies and three interval heats. The paired and robust tables use the 27 comparisons, the 10 LiF–KF liquidus points, and the 25 native-unit enthalpies as separate sets. The top-three metric averages the three largest absolute errors within each set. For all six primary groups, inspect [scores.csv](results/scores.csv) and [predictions.csv](results/predictions.csv).

### Model keys

- **fixed** is the original temperature-independent weighting. **density** and **tilt** vary mean weights. **relax** and its five controls minimize a relative entropy cost plus interaction energy. See [population.py](population.py) and [model.py](model.py).
- **bond** scales ordering free energy by local availability. **weighted_field** instead scales the bias before minimizing the ordering free energy. **anchored_field** also preserves the original Gibbs surface at 764.976822 K. The field and anchored field have the same enthalpy and heat capacity. Their activities differ away from the anchor.
- **anchored_frozen**, **anchored_center**, **anchored_shared**, **anchored_random** and **anchored_add** change path statistics or the bias rule. See [environment.py](environment.py) for all 21 environment variants. The continuous box certificate covers anchored_field and anchored_frozen. The histogram, density derivatives, vibrational modes and pure standards are external inputs beyond the ten inherited liquid coefficients.
- The heavy-salt transfer exercise uses separate historical anchors and specified amplitude rules. Its results do not enter the primary comparison. See [transfer_phase.csv](results/transfer_phase.csv) and [transfer_feasibility.csv](results/transfer_feasibility.csv).

## Where to audit the results

| Question | Files under results/ |
|---|---|
| Which cases fail repeatedly? | robust.csv, paired.csv, grid_balance.csv, point_grid.csv, native_tail.csv |
| Do uncertainty or source choices change the ranking? | common_error.csv, width_wins.csv, omit_one_group.csv, reading_heat.csv |
| Can mean coordination change fast enough? | central_limits.csv, path_counts.csv, heat_cost.csv, moments.csv |
| Are heat and curvature positive throughout? | anchored_bound.csv, box_limits.csv, box_paths.csv, box_margin.csv |
| Do the curves introduce extra extrema? | turns.csv, phase_shape.csv, scenario_shapes.csv |
| How sensitive is the equimolar peak? | peaks.csv, heat_windows.csv, peak_design.csv |
| Which new compositions could discriminate the mechanisms? | two_point_best.csv, pair_budget.csv, three_points.csv |
| Do other studies agree? | historical_balance.csv, external_scores.csv, calvet_scores.csv, activity.csv, transfer_heat.csv |

The peak study uses 980 K and 1060 K as illustrative cutoffs, leaving intermediate predictions unclassified. Coarse grid maxima in scenario_shapes.csv are refined in peaks.csv. The 40 K window design is conditional on the inherited scenarios and excludes additional errors in sample composition and temperature. It would probe the inherited equimolar law. The composition contrasts are needed to test the field itself.

## A direct check on the KF-rich discrepancy

[The two nearest KF-rich markers](results/kf_contrast.csv) are especially informative. At 1121 K and 9.710 mol% LiF the measured enthalpy is −2950 ± 850 J/mol. At 1176 K and 9.848 mol% LiF the digitized value is about −1483 J/mol, with an unreadable width. The observed change is about +1467 J/mol. Evaluating at each actual composition, the anchored model gives +88 J/mol centrally, and +14 to +149 J/mol across the grid.

Even allowing an arbitrary common additive offset, the change can agree within both reported intervals only if the missing 1176 K half-width is at least 468 J/mol for some grid case, or 529 J/mol centrally. This follows by subtracting the known width from the absolute discrepancy in the difference. These are required widths under the model, **not estimates of experimental uncertainty**. This calculation fixes the digitized centers, allows no differential bias and uses two different methods. Because the compositions differ, dividing by 55 K would not be a constant-composition heat capacity. Recovering the missing width or obtaining matched measurements near 10 mol% LiF is a higher priority than altering the order parameter.
