# Local connectivity in molten LiF–KF

Read [the seven-page report](connectivity.pdf). The [earlier microscopic reduction](../framework/reduction.pdf) gives the mean-field limit. All calculations in this supplement leave the original parameters and calculators unchanged. No new expensive simulation or parameter optimization was used.

## Decision

Retain the mean-field Gibbs function as the working reference. The arrangement of the same number of neighbors strongly affects heat storage, even when the interactions per edge are identical. A model with loops gives competitive phase residuals and cool calorimetry under one set of transferred coefficients. Its absolute hot enthalpies disagree. Energy shifts alone cannot reconcile those levels with the existing Gibbs anchor. The model is an explanation to investigate, without an independent basis for replacing the reference.

A separate test shows why further thermal refinements cannot make every enthalpy fall inside its quoted scale. The enthalpy series at 1121 K and the two hotter series require disjoint ranges for the constant composition asymmetry. One observation at 9.71 mol% LiF controls the discrepancy. Every measurement remains in the full comparison. A factor of 1.396 on the original scales permits a common shape when the three equimolar levels are free. Measurement scales from different sources have no shared confidence interpretation.

## Reproduction

Run in this directory next to framework/ and microscopic/. The ZIP retains the necessary paths and prior inputs. Python 3.10+, NumPy, SciPy and Matplotlib are required. For the report use pdfLaTeX with Latin Modern and the packages listed in the preamble of connectivity.tex. No network or GPU is needed.

```bash
bash reproduce.sh
# Tables, plots and tests only
bash reproduce.sh --no-tex
# Numerical tests
python3 -m unittest -v
```

The ZIP also contains a manifest. Run `sha256sum --check --quiet SHA256SUMS` from the extracted root before regenerating files. The previous studies are included only as supporting reports and inputs. To rebuild this supplement's ZIP, run `python3 bundle.py` after rebuilding the report.

## Reading the tables

All tables are under results/. Temperatures and fields are in K, molar energies in J/mol, slopes and heat capacities in J/mol/K. Geometries are idealized effective networks, without an assignment of individual spins to identifiable molecular species. The ordering comparison counts the same effective number of sites per equimolar formula unit as the parent model. A group is a fully connected set of sites. In a branching network distinct groups share at most one site and the incidence graph is locally tree-like.

| Files | Contents |
|---|---|
| central, curves | Central network predictions and 501-point equimolar temperature scans |
| scenarios, sensitivity | Old parameter grids evaluated without recalibration. A win requires smaller RMS and smaller maximum absolute error than the same source's reference on the same inputs |
| matched | Degree-matched controls with previous coefficients for 6, 8, 12 and 24 neighbors. The size-2 rows reproduce the older calibration |
| finite, loops, chain_curves | Exact isolated cells, infinite transfer chains, homogeneous branching approximation and plotted functions |
| loop_grid, loop_summary | Comparison of enthalpy levels with three caloric summaries for the one-link chain, groups of five and each parameter source's baseline |
| response | Illustrative signed response channels. Max slope is a local message-iteration diagnostic. The reversed-sign triangle case above one is a stress test only |
| offsets | Feasible bounds on constant shifts with the previous Gibbs anchor. Ulo greater than Uhi indicates infeasibility. The entropy bounds apply to the central hot intervals. Counts additionally require both cool summaries |
| shape, asymmetry, leave_one_out, scale, calibration | Fixed-asymmetry enthalpy tests and free-asymmetry interval bounds. Lower greater than upper means an empty intersection. The calibration shifts are sensitivity examples, without a covariance model |

The source column identifies inherited coefficients. The mean-field grid contains 441 cases. The eight-edge grid, labeled graph8, contains 417 resolved cases out of the original 441. The missing 24 had no solution in the prior analysis. The network column identifies the evaluated graph. The graph names map to group memberships in network_groups.py. The mixed example has groups of sizes 3, 3, 4 and 2. Quartets has sizes 4, 4 and 3. Isolated in central.csv means a single nine-site clique. Isolated in loops.csv means a square of intersecting row and column groups. The two structures have different state counts.

The label cool denotes an 884–1083 K equimolar secant compared with the pooled correlation. Direct uses the earlier nine-drop weighted observation operator and the constant pure baseline. Hot denotes the 1176–1360 K secant. The three slope comparisons share data. Both_levels uses the two unshifted digitized hot intervals, not the anchor-adjusted inputs used during the earlier calibration. Joint in loop_summary requires both cool comparisons and both hot levels. The slopes column instead requires both cool comparisons and the hot secant. Counts are sensitivity diagnostics. All 25 enthalpy central values contribute to residuals, whereas only the 22 readable half-widths constrain shape. Ten liquidus points have no measurement-specific bars.

## Inputs and checks

The [prior source ledger](../microscopic/sources.md) identifies the original experimental sources. This supplement reads measured columns from microscopic/results/rotor_points.csv, the two inherited grids from stress.csv and degree controls from graphs.csv. For each inherited scenario the static energy is recovered using the original topology and its old 1176 K enthalpy constraint before transferring the same energy to every alternative. The 1121 K point was checked against [Capelli, Table 3.2](https://repository.tudelft.nl/file/File_dcb1131a-b8be-480e-bfb6-500c1d149012?preview=1#page=42). The scanned thesis SHA256 is ee06d51d984a75805a123912f51fc03f8c3ca7e48239b6518e449c73d826eeb3.

The tests compare against direct microstate enumeration, numerical temperature derivatives, a periodic two-cell trace, independently derived transfer formulas, inherited calculations and an independent linear program for the shape test. The graph counts and response strengths are assumptions. Selecting them based on these results would be model selection and would require new evidence. The study concerns the homogeneous liquid branch and retrospective comparisons with pure solid references. It gives no engineering qualification.
