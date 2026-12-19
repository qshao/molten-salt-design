# Electronic nonideality and symbolic mechanisms in molten fluorides

Study 28, 16 December 2026. Start with the [20-page report](report.pdf), [offline mechanism explorer](explorer.html) or [mathematical derivations](proof.md). The explorer uses embedded results and runs without a server. The report's pages 17–19 explain the two exclusion tests and the twenty symbolic networks. See the [evidence ledger](sources.md) for original records and attribution, and the [decision log](record.md) for the sequence of exploratory choices.

## Research decision

Keep the ten-coefficient trace model as the comparison point. Six inherited groups pass jointly for 332 of 441 thermal inputs, up from 306 in the earlier trace family. The largest scaled error across the grid goes from 1.939 to 1.946. A different single-axis response controls that extreme better but has more repeated large misses. Independent heat and ternary discrepancies are substantial. These are sensitivity counts, not probabilities.

The 10 mol% CsF liquidus and a 4.3 mol% pressure measurement are both close under one gas convention. Yet the predicted low event at 621.39 K is 40.16 K below the four-composition mean. By the 10 mol% low event, equilibrium predicts 71.5% liquid by mass. The independent 10 wt% series has a different composition and an onset of 651.75 K.

Across 44 models and 441 paired thermal inputs, an affine inequality excludes fixed convex combinations from satisfying both the 900 K pressure band and the assigned four-solid onset at 659.15 K. With the six unembedded controls removed, even a variable convex combination of the remaining whole Gibbs energies lies at least 143 J/mol below the required plane at one composition at 659.15 K. This last result is inconclusive at 651.75 K. The supporting solid phases and event assignment matter. No claim applies to all possible Gibbs functions.

Twenty symbolic networks introduce smooth binomial gates on induction, with or without a new positive contact strain cost. The largest central onset with positive sampled curvature is 640.48 K. None resolves the full discrepancy. The study screens forms retrospectively. There are no newly fitted parameters, trained networks, molecular trajectories or electronic-structure runs.

## Reproduce

Keep the sibling directories from the package in place. Run the commands below from the directory containing this guide. Use an isolated Python environment. The numerical rebuild reads only local inputs, including inherited tables. Setup needs the packages in [requirements.txt](requirements.txt), tested on Python 3.13.11. The composition bound requires a C++17 compiler named c++ (tested with GCC 13.3). For the report use pdfLaTeX with Latin Modern and the packages listed in [report.tex](report.tex) (TeX Live 2023). The shell driver uses Bash and a temporary build directory.

~~~sh
python -m pip install -r requirements.txt
bash reproduce.sh
~~~

Use **bash reproduce.sh --numbers** for the 163 results CSVs and tests, or **bash reproduce.sh --no-tex** to include the nine vector charts and HTML. Calculations can take several minutes. To test included outputs alone use **python -m unittest -q test_transfer**. The complete build includes the tests. Do not use Python optimization flags, which suppress the numerical assertions. The figures and TeX build have fixed metadata dates. Different compilers, BLAS, libraries and fonts can change low bits and PDF bytes.

For the archive use **python bundle.py**. It includes the inherited study 27 inputs and readers in their original relative layout. Run **sha256sum --check --quiet SHA256SUMS** from the extracted root before regenerating any tables. Archive construction writes the zip in the parent directory. Optional extraction scripts require original files as described in the ledger. Their processed numerical inputs are already included. No source PDFs are required for the calculation.

## Try an individual state

~~~sh
python predict28.py LNKC 900 .445005 .110055 .40194 .043
python predict28.py LNKC 900 .445005 .110055 .40194 .043 --family mix3_1
python predict28.py LNKC 900 .4185 .1035 .378 .10 --family liquid_soft_coupled
python predict28.py LKC 661.2 .455 .300 .245
python predict28.py LK 1121 .5 .5
~~~

L, N, K and C denote LiF, NaF, KF and CsF. Give only active components in that order, with positive mole fractions summing to one, and temperature in K from 550 to 1360. The homogeneous continuation can be below the liquidus. Read the solid flag, relative curvature and drives before using its properties. A separate Rb investigation is in the report and tables. The calculator gives Cs-equivalent pressure only at 900 K under the piecewise ideal monomer/dimer convention. The first example gives 0.520071 Pa. This is a research tool with unresolved phase assignments.

## Reading the results

All files below are under [results](results). Unsuffixed energies are normally J per mole of neutral salt components, temperatures K and heat capacities J/mol/K. The INL heat analysis uses J/g, and external liquid heats use J/g/K. Graphical uncertainties cover location only. Inspect the source ledger before interpreting a width. Missing entries, unclassified events and unresolved roots are explicit. A negative infinite excluded-phase drive means no remaining solid competitor. An empty onset_failures.csv contains its header only.

| Question | Tables or scripts |
|---|---|
| Which observations were used? | inputs, main_points, mass_inferred, dsc_events, external_readings |
| Can entropy and caloric constraints coexist? | main_reactions, weighted_barton, budgets, heat_drop, chords28, enclosures |
| Do solid references matter? | energies, vibrations, formation, solid_bound, edge_obstacle, tri_ties |
| What is the common family? | path28.py, assembly.py, fields28.py, competition.py, phase_reference.py |
| How do earlier and current models compare? | ../consistency_limits/results/cages.csv, path_compare, path_host, path_grid, path_sensitivity |
| Where are the worst errors? | final_scores, final_binary, final_contacts, final_panels, external_heat |
| Do thermodynamic derivatives behave? | simplex_bound, simplex_cross, path_loss, positive, shell_shape, network_shape |
| Are the observables compatible? | pressure_target, table_vapor, window, melt_curve, melt_heat, inequality_expanded, witness_expanded |
| What do the quantum models add? | electronic.py, quantum28.py, shell_spectrum, shell_range, shell_scores, shell_scenarios |
| What does each symbolic network do? | symbolic28.py, network, network_grid, network_shape, pointwise_expanded, springs |

For the central comparison choose common, bath, trace, large:optical:6, SP, carry. The same case is called trace in final and network tables. The network prefix mix means screening, plus means additive strain, switch means replacement by strain. The next digit is the minimum count and the final digit the number of response directions. Three unresolved roots are retained in network.csv and excluded from network_grid.csv. Treat nonpositive curvature as a failure of the homogeneous-liquid assumption. Model selection using the same records makes all accuracy results retrospective.

The clean numerical verification rebuilt the original tables first, then the symbolic expansion. A later extraction was rerun through the electronic tests and resumed at symbolic28.py after the long shell process ended. The combined 163 CSVs, nine figures and offline HTML matched. The interface logic was checked for all twenty selections in Node. A local Chromium startup restriction prevented a browser screenshot. The PDF was compiled and inspected separately.
