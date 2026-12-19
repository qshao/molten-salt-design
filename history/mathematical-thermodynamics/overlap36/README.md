# Study 36 · Symbolic Gibbs energies for molten alkali halides

[Scientific report (25 pages)](report.pdf) · [Offline browser](explore.html) · [System results](results/grades.csv) · [Evidence ledger](sources.md) · [Equations and derivations](theory.md) · [Research history](plan.md)

**The strict target remains unmet.** The reference ledger includes 391 nominal temperatures in 34 common-halide chemistries. A pass requires an absolute error strictly below 10 K at the reported composition. The two nominal LiF–CsF observations at 75 mol% CsF differ by 31.1 K. Even the midpoint has a worst error of 15.55 K. The smallest possible largest distance to the two reported intervals is 12.80 K. [Lipkina, Table 5.2](https://hdl.handle.net/10155/1220) and [Dixon et al., Table S3](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx) are both retained. Measured batch masses, sample composition, heating history and which event was detected matter. This conflict concerns one single-valued curve at the nominal input.

## Decision and evidence

| Liquid | RMS, K | RMS weighting systems equally, K | Peak, K | Below 10 K | All points pass |
|---|---:|---:|---:|---:|---:|
| Study 35 liquid with current solids | 46.14 | 51.86 | 172.05 | 121 | 2/34 |
| SP binary assessment and symmetric extension | 18.26 | 29.22 | 97.94 | 256 | 6/34 |
| C1 pair reference | 18.06 | 28.64 | 108.52 | 229 | 6/34 |
| A3 chemical association | 18.00 | 25.61 | 87.44 | 231 | 8/34 |
| V12 overlapping environments | 16.87 | 20.73 | 76.35 | 228 | 6/34 |
| V1 overlapping environments | 17.00 | 22.59 | 73.76 | 227 | 7/34 |
| JV12 with neighbor entropy | **16.69** | **20.60** | 73.74 | 224 | 7/34 |
| JV1 with neighbor entropy | 16.87 | 22.55 | **71.27** | 224 | 7/34 |

**Keep V12 as the development reference.** JV12 reduces point RMS by 0.18 K but loses four passes. JV1 has the smallest maximum in this final comparison. SP is stronger on coverage at 10 K and remains the practical benchmark for these historical binaries. The SP extension uses the [Sangster–Pelton assessment](https://doi.org/10.1063/1.555803) and a Muggianu extrapolation implemented here. The study does not establish a design-grade phase database.

* The common fluoride and chloride families each allow Li, Na, K, Rb and Cs. All ten pure standards remain separate. The 20 binary chemistries contribute 302 rows, 12 ternaries contribute 86, and two four-cation systems contribute three. The five-cation simplex enters the stability tests only. The data include diagram markers, historical contacts and tabulated temperatures. The points are dependent and event identity is sometimes ambiguous.
* V12 reduces absolute error on 17 of the 19 reported multicomponent contacts relative to C1. It improves only 29 of 70 section markers. The 19-point maximum falls from 108.52 K to 60.91 K while the section maximum rises from 70.87 K to 76.35 K. The gain does not transfer uniformly.
* Of the 15 primary entries with reported temperature widths, JV12 meets one width and has four raw errors below 10 K. A separate sensitivity allows favorable diagram coordinates on 244 readings and the reported intervals on those 15. JV12 still has a largest remaining difference of 63.01 K. These are graphical scenarios and reported widths with different meanings. Unreported uncertainties receive no invented allowance.
* A separate set of 26 explicitly labeled liquidus readings has 14 passes for JV12 and a maximum of 37.05 K. Five of the 26 lie outside the primary list. The extended set of 396 gives 226 passes and 16.80 K RMS. The 428-row diagnostic contains alternatives and repeats.
* For 512 joint input perturbations V12's median maximum rises to 94.39 K. RbCl–CsCl is the only binary that passes all points in every trial, on just four observations. Perturbations test sensitivity and have no probability interpretation.
* The nominal liquid curvature has a numerical lower bound of 0.10 times ideal over 450–1500 K for V1, V12 and the six neighbor extensions. A more flexible 18-draw candidate passed a grid but has a negative second derivative near dilution and was rejected. Double precision and a pivot margin are used without directed rounding.
* The liquid uses structural decisions, with zero continuously fitted coefficients. A conservative count gives eight scalar choices for V12 and nine with J. The large discrete search is itself a source of selection bias. Existing solid and pure-state inputs are separate from this count. No molecular simulations were run. Polarization is a model based on ion descriptors. No microscopic cluster populations or quantum charge fluctuations were measured.
* Composition-independent nonnegative averaging of the 18 reported Gibbs surfaces still forces at least 54 misses, subject to the shared solids and normal single liquidus crossing. Any convex adaptive average of the 12 combinations still misses at least 33 binary readings by a supporting-plane test. A direct trial of 90 adaptive selectors found no improvement on V12 in equal-system RMS. The three fixed references were included. These diagnostics do not require fitting continuous weights.
* The transfer calculations repeat model selection with systems, cations or anions withheld. Prior observations influenced the dictionaries. A genuinely new family is needed for an independent test.

The most useful next measurements would distinguish first melting from the last solid in NaF–KF–CsF, check the phase and K/Rb partition in NaF–KF–RbF, and repeat LiF–CsF around the conflicting composition. [Page 24](report.pdf#page=24) compares a specific FLiNaK first-solid prediction under CsF addition. [Page 25](report.pdf#page=25) gives the proposed tests. Retain the original ledger for any future revisions.

## Run locally

Open **explore.html** in a browser with JavaScript enabled. It is self-contained and makes no network requests. Select a model or chemistry, inspect the first solid, sort the signed residuals or export the current table as CSV. Scope and chemistry control the summary. Table filters affect only the table and its export. The bounds apply only to the specified constant-weight ensemble. Open **report.pdf** for the evidence, equations and plots.

Use Python 3.13 with the versions in [requirements.txt](requirements.txt). The numerical rebuild uses NumPy, SciPy, a C++17 compiler accessible as c++, Bash and an executable temporary directory. Rebuilding the figures also requires Matplotlib and pdfLaTeX with the packages at the top of report.tex, including Latin Modern, microtype, fancyhdr and booktabs. All inputs are local. Run commands from this study directory, with Python assertions enabled.

~~~bash
python -m pip install -r requirements.txt
bash reproduce.sh --check
python predict36.py --temperature 900 --model V12 LiF=.4185 NaF=.1035 KF=.378 CsF=.1
python predict36.py --temperature 1050 --model JV1 NaCl=.5 KCl=.5
~~~

The first example gives a liquidus of 743.764 K, solid NK and a mixing enthalpy of −5423.15 J/mol at 900 K. Use formula mole fractions summing to one for a common halide. Supported liquids are C1, V1, V12, JC1, JV1 and JV12. The temperature argument sets the point for the liquid properties. The liquidus is solved separately. The 10 K scan brackets roots and root finding refines the crossing. Very close roots could evade this scan. Below the liquidus, homogeneous liquid properties are hypothetical. Mixing quantities use pure liquid references per mole of salt. A positive solid drive favors precipitation. The calculator does not compute complete multiphase fractions.

~~~bash
# Recreate all tables, run the tests, then rebuild the figures, browser and report.
STUDY36_WORKERS=5 bash reproduce.sh
# Rebuild just the tests and publications from existing numerical tables.
bash reproduce.sh --figures
# Create the archive in the parent directory.
python bundle.py
~~~

Other flags are --tables for numerical work only, --numbers to include the tests, and --check for the 46 tests using existing results. Full numerical rebuilds take tens of minutes here. The worker count defaults to three. The script limits the linear algebra thread counts. It writes results in place and prints the temporary build directory. Use a separate extracted copy to preserve a distributed reference. From the archive root run the following before changing files.

~~~bash
sha256sum --check --quiet SHA256SUMS
bash overlap36/reproduce.sh --check
~~~

Binary reproducibility depends on the numerical environment, including the compiler and TeX installation. Where environments differ, compare numerical residuals and event identities before comparing hashes.

## Map of the evidence

| Question | Primary files |
|---|---|
| What is the intended comparison? | [Research log](plan.md), [source details](sources.md), [earlier ledger](study35.md), [derivations](theory.md) |
| Which model wins under each metric? | [Group scores](results/grades_groups.csv), [system scores](results/grades.csv), [temperature subsets](results/final_temperatures.csv) |
| Which points were scored? | [Core and alternative records](results/final_points.csv), [additional model outputs](results/combo_points.csv), [supplementary upper events](results/arrest_dixon.csv) |
| Which errors survive allowances? | [Conflict](results/ten_identical.csv), [weighed samples](results/ten_mass.csv), [diagram coordinates](results/readout_points.csv), [favorable distances](results/readout_groups.csv) |
| Are caloric properties and pressure credible? | [Property scores](results/audit_scores.csv), [pressure](results/cluster_vapor.csv), [combined scores](results/combo_scores.csv) |
| Which solids and contacts were tested? | [Branch checks](results/topology_stats.csv), [invariants](results/arrest_ties.csv), [Rb feeds](results/readout_arrests.csv), [mass bounds](results/coexist_bound.csv), [four-cation limits](results/fourth_face.csv) |
| What was ruled out? | [Polynomial exclusions](results/dual_replay.csv), [cluster sizes](results/budget_sizes.csv), [strength](results/budget_strength.csv), [unstable model](results/final_caution.csv) |
| Which models have continuous checks? | [Base expressions](results/full_certificate.csv), [overlap](results/volume_certificate.csv), [combinations](results/combo_certificate.csv) |
| How does selection transfer? | [Three versus 140](results/final_transfer.csv), [12 combinations](results/combo_transfer.csv), [descriptor perturbations](results/grades_sensitivity.csv) |
| Can model averaging help? | [Fixed weights](results/hull_groups.csv), [fixed crystal](results/hull_solid.csv), [adaptive bounds](results/adaptive_groups.csv), [adaptive selection](results/draw_transfer.csv) |

The 39 input CSVs are under inputs. Numerical tables and vector plots are under results. The report source is [report.tex](report.tex). The exact build order is in [reproduce.sh](reproduce.sh). Earlier screens use smaller databases and may use the same shorthand for a different control. Use the group labeled **core** in grades_groups.csv for the 391-row comparison. Curves from assessed heat correlations are calculated diagnostics. The copied historical ledger refers to the previous study's file layout.

Use the zero-based ID in final_points.csv with law=V12 and primary=1 as the observation key. The first temperature column T in that file is the target. In combo_points.csv, T is the computed value. Join by ID and use the model-specific error, in kelvin. The browser combines these sources. A chemistry key concatenates the cation letters in mole-fraction order and the halide. L, N, K, R and C denote Li, Na, K, Rb and Cs. LN, NK and KC in the phase column are solid solutions, as are codes with a plus. LC and LR indicate compounds. A single letter denotes a pure endmember.
