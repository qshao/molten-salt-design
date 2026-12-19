# Consistency limits for molten fluoride liquids

[Read the 19-page report](report.pdf) · [Derivations](proof.md) · [Evidence ledger](sources.md) · [Exploration log](record.md) · [All numerical outputs](results)

## What to carry forward

Use the directional trace with the original ternary entropy as the next LiF–NaF–KF research equation. Keep the dipole response for worst-case comparison. The [earlier recommendation](../coordination_response/README.md) changes because three previously obscured widths can be read from the source figure. The earlier observations and all inherited numerical coefficients stay fixed during comparison. This work explores mechanisms retrospectively, with no coefficient optimization or new molecular simulations.

| Response | Central scaled RMS | Central max | Worst across scenarios | Cases with repeated errors over 1.5 | Pass / 441 |
|---|---:|---:|---:|---:|---:|
| Fixed | .848 | 1.976 | 3.006 | 361 | 78 |
| Earlier anchored field | .830 | 2.564 | 2.851 | 414 | 3 |
| Additive | .638 | 1.621 | 2.449 | 239 | 198 |
| Trace | .593 | 1.620 | 1.939 | 54 | 306 |
| Dipole | .627 | 1.644 | 1.854 | 44 | 280 |

The working screen requires RMS ≤ 1 for each of six groups, maximum ≤ 2 and second-largest absolute error ≤ 1.5 on the 30 scaled observations. Every observation counts once in the point RMS. Scale meanings differ. The grid is a set of pre-existing sensitivities and the counts have no probabilistic interpretation. The screen excludes phase markers with no reliable point uncertainties, external simulation checks, apparent activity ranges, competing FLiNaK heat series and Rb/Cs transfer. The report evaluates those separately. Major unresolved cases preclude a general accuracy claim. These are research calculations.

## Reproduce

Keep all sibling directories in the archive. From its root, check the supplied files and enter this study.

```bash
sha256sum --check --quiet SHA256SUMS
cd consistency_limits
python -m pip install -r requirements.txt
bash reproduce.sh
```

Use a suitable Python 3.13 environment. The tested library versions are pinned. The default rebuilds numerical tables, tests, figures and the PDF. It needs Bash and pdfLaTeX with Latin Modern, amsmath, amssymb, microtype, xcolor, booktabs, graphicx, fancyhdr and hyperref. Run without Python optimization flags to keep interval assertions active. No network, GPU, raw simulation or original PDFs are needed after dependencies are installed. Different software and fonts can change file hashes.

- `bash reproduce.sh --numbers` runs calculations and tests only. Matplotlib and TeX are unnecessary for this mode.
- `bash reproduce.sh --no-tex` also generates vector figures.
- `python -m unittest -q test_consistency` checks the current results. Run after the numerical calculations.
- `python bundle.py` rebuilds the package one directory up, with selected earlier dependencies, an entry guide and checksums. The package supports this study. Some links in prior reports refer to work beyond the package.

## Use the homogeneous liquid calculator

```bash
python predict27.py 1121 .0971 0 .9029
python predict27.py 800 .465 .115 .42
python predict27.py 1200 .465 .115 .42 --law dipole --motif triangle
```

Supply temperature in K and mole fractions in LiF, NaF, KF order. Allowed temperatures are 732.9–1360 K. The default is `--law trace --motif flat`. The alternative laws are dipole, pair, add and fixed. Motifs include triangle, ring and off. Use the alternatives as controls. Output is JSON per mole of neutral formula units, with pure-liquid activity references. The first example gives −1573.40 J/mol of mixing and liquidus 1089.32 K. The second gives 1.7850 J/g/K of total liquid heat capacity. The nominal composition has a calculated liquidus near 734.65 K. The nearby three-solid invariant is 732.91 K at (.465241, .113868, .420891).

A true `below_liquidus` means a continued homogeneous branch. A true `below_reference_liquidus_root` flags a phase root below the adopted temperature interval. Do not use either observation as evidence for an equilibrium homogeneous melt. The continuous certificates cover the declared equations only. The CLI does not extrapolate these formulas to Rb or Cs.

## Evaluate a future three-temperature experiment

At 9.71 mol% LiF in KF obtain liquid enthalpies relative to one common reference, in order at 1121, 1176 and 1360 K. Page 17 proposes the deviation Q of the middle point above the line joining the outer points. A common zero and any constant heat baseline cancel. Computation requires one instrument-independent enthalpy basis. Include temperature and sample contributions to the extent they have been propagated to those enthalpies.

```bash
# Synthetic example for an interface check only
echo '{"H_J_mol":[0,4070,17134],"covariance":[[200,100,100],[100,200,100],[100,100,200]],"half_widths":[30,30,30]}' > example.json
python heat_check.py example.json
```

The example gives Q = 127.03 J/mol, standard uncertainty 12.83 J/mol, bounded half-width 60 J/mol and a difference of interval-average heats of 3 J/mol/K. Covariance in squared J/mol and individual deterministic half-widths in J/mol are optional and treated separately. A covariance matrix must be symmetric positive semidefinite. No confidence level is assumed. A zero result for a perfectly shared error reflects cancellation.

For the real test, trace predicts Q of 23–78 J/mol. At one old width with local enthalpy convexity the data require at least 387 J/mol. At 1.431 widths the intervals touch. These are design hypotheses. Record both Q and the 55 K increment with the same reference convention. The two results share measurements.

## Where to inspect the calculations

All names in the right column refer to CSV files in [results](results).

| Question | Entry scripts | Tables |
|---|---|---|
| What changed in the data? | base27, reevaluate | figure, observations, prior_scores, prior_sensitivity, prior_residuals |
| How is the liquid defined? | cages, cage_scores, thermal_motif | cages, cages_detail, cages_points, cages_raw, cages_against_add, cages_ter |
| Is one weak group hidden? | comparisons, study_uncertainty, count_tests | common_binary, other_edges, risk, thresholds, width_stress, reading_stress, deletion, correlation_series, count_cross |
| Which conditions are guaranteed? | cage_bound, extra_bounds, shape_tests | cage_boxes, cage_paths, cage_certificate, loop_certificate, cage_scan, cage_simplex |
| Can the KF observation be reconciled? | caloric_bound, finite_levels, contrasts, discrimination | thermal_bounds, levels_bound, affine_limits, contrast_gap, design_scenarios, design_limits, design_drift |
| How are heat measurements compared? | drop_heat, drop_diagnostics, secondary | drop_audit, drop_pure, drop_kernel, drop_kf, secondary_Cp, activity_windows |
| What do the archived simulations imply? | semigrand, motif_check, motif_bounds, dilution | cages_sim, trace_bounds, dipole_bounds, motif_bounds, dilution |
| Does the law transfer? | independent_cs, assessment, standards, activities_cs, transfer_tests, imbalance | other_assessment, cs_activity, liquid_alternatives, heavy_heat, heavy_phases, imbalance_phases, imbalance_detail |
| Can entropy preserve the old phases? | invariant_test, tangent_gaps, reconstruction, phase_limits | junctions, integral, contact_gaps, inverse_limits, phase_conflict |

Grid coordinates i,j range from 0 to 20. The central scenario is (10,10). For the partner code j in the binary drop and transfer tables, 2, 3 and 4 mean KF, RbF and CsF respectively. The liquid composition x is the LiF mole fraction on those edges. Residuals are model minus observation. A top-three score averages the three largest absolute errors. A negative signed gap in a one-sided separation test means that the tested bounds overlap. It does not establish agreement with the full data.
