# What the molten-salt liquidus measurements constrain

**Recommendation for AIChE Journal.** Develop a methods paper on how to test whether a stable Gibbs function can explain measured phase boundaries. Two ternaries now demonstrate that matching every nominal temperature can coexist with severe errors between or beyond the measured points. The evidence supports a conditional mathematical result. A claim that Study 38 is generally more accurate than modern assessments would go beyond these tests.

[Derivation and checks](METHOD.md) · [Comparison figure](results/validation.pdf) · [Row-level comparison](results/matched.csv) · [Prior publication review](../publication-review/README.md) · [Replay](replay.sh)

![Two sections of the directional construction and the comparison of five fluoride sections](results/validation.png)

The upper panels show diagnostic constructions. The lower panels compare the unchanged research model, the project implementation of Sangster–Pelton and an independent published assessment. Pooled refers to the five sections shown. All temperatures use kelvin. A pass requires an absolute error strictly below 10 K. The historical 391-row benchmark and its errors are unchanged.

## 1. Verification of the thermodynamic argument

An independent calculation starting with the scalar mixing Gibbs function reproduces the earlier NaF–KF–CsF construction's 20 roots to within 4 × 10⁻¹² K. The largest discrepancy in dimensionless Study 38 partial potentials over 61 checked feeds was 1.8 × 10⁻¹⁵. These figures measure numerical agreement. Both implementations use the same physical coefficients. The interval checks use the existing arithmetic engine. This is an internal replication, with external proof review still open.

At the nominal 851.2 K invariant and with Study 38 thermal continuation, the earlier lower bound on the peak liquid curvature relative to ideal was 6.05209. Integrating the local inequality before applying Cauchy–Schwarz gives 6.05212. Keeping the KF–CsF binary energy at a single test point limits the global curvature floor to 0.50796. The resulting required spread exceeds **11.91** at 937.67 K. Allowing a hypothetical 5 kJ/mol transfer-enthalpy change reduces the peak requirement to 4.82. The 841.2 and 861.2 K cases are separate sensitivity scenarios. They do not establish a uniform minimum over the intervening interval. [Bounds](results/bounds.csv) · [Root checks](results/roots.csv)

The independent derivation separates first melting, final melting and exact invariant coexistence. An ideal positive control, deliberately inconsistent temperatures, 100 convex analytical test liquids, a phase-balance check and a smooth-maximum derivative check all passed. The first-melting example gives a conditional 10.5 K minimum worst error in LiF–NaF–RbF. [Method](METHOD.md) · [Tests](controls.py)

## 2. Transfer to a second chemistry

For LiF–KF–CsF take the 661.2 K nominal eutectic in [Dixon et al., Table 7](https://www.osti.gov/servlets/purl/3028744) as coexistence of LiF, KF and LiCsF₂. Treat the 27 upper visual-polythermal markers on the two Figure 8 sections as equilibrium liquidus temperatures. These are explicit hypotheses about the events. [Event ledger](../cycle1/results/event_map.csv)

| Comparison using Study 38 thermal continuation | Required peak relative curvature above | RMS of Study 38 on upper markers | Worst |
|---|---:|---:|---:|
| NaF–KF–CsF, invariant to Fig. 10 | 6.052 | 23.86 | 60.31 |
| LiF–KF–CsF, invariant to Fig. 8a | 1.041 | 23.58 | 50.01 |
| LiF–KF–CsF, invariant to Fig. 8b | 2.026 | 10.88 | 22.83 |
| NaCl–RbCl, pairs of tabulated liquidus readings | 0.859 | 13.33 | 24.41 |

The upper-marker statistics exclude the invariant. The chloride bound has no invariant assumption. Each bound is necessary and can be loose. Similar RMS errors can carry very different implications for the liquid response. These data do not identify a common microscopic cause. [Invariant test](results/invariants.csv) · [Upper pairs](results/transfer.csv) · [Individual inequalities](results/pairs.csv)

For an independent event source we also used the 15 explicitly tabulated, unstarred mixture liquidus values at ten compositions in [Kang, He and Lu, Table 1](https://www.mdpi.com/1996-1944/15/18/6411). Their section 3.2 explains the anomalous 30.6 mol% heating measurement. All 93 temperature-separated pairs survive the necessary gain test under Study 38, yet only 9/15 readings meet the target. The project SP control scores 8.91 K RMS, 21.93 K peak and 12/15. Heating and cooling at one feed are correlated. We use the project's capped solid phases throughout, so this is not a reproduction of Kang's fitted CALPHAD model.

### A successful construction that fails prediction

The isotropic construction from the first ternary gave negative separation slack on the combined LiF sections for the tested ideal penalties 0.38, 0.45 and 0.60, even using only high-temperature constraints plus the invariant and branch conditions. This excludes those restricted constructions. Adding a quadratic penalty along xLi − 0.2 xK allows a stable solution while keeping binary energies and the original caloric functions. The interval check covers the entire liquid triangle from 650 to 950 K. [Trials](results/lkc_tests.csv) · [Stability](results/directional.csv) · [Roots](results/lkc_roots.csv)

| Data used for the construction | Data scored | RMS | Worst | Strict passes |
|---|---|---:|---:|---:|
| Both sections and invariant | Same records | 8.70 | 9.73 | 28/28 |
| 8a and invariant | 8b only | 45.77 | 81.51 | 1/12 |
| 8b and invariant | 8a only | 23.41 | 50.01 | 4/15 |
| Earlier NaF–KF–CsF seven records | Remaining thirteen | 46.46 | 74.10 | 2/13 |

The two LiF sections were withheld from each other's plane solves. Both had been studied earlier and both informed selection of the construction. A genuinely prospective source remains outstanding. The joint example uses **84 local plane entries** before constraints. It remains a feasibility demonstration outside the ten-coefficient limit. No new molecular simulations or fits of continuous molecular interaction parameters were used.

The joint example drops 35.42 K over 0.113 mole percentage points of LiF on the same Cs-rich branch and 27.44 K over 0.069 mole percentage points of CsF on the same compound branch. These are finite sampled differences, not discontinuities. The two cuts show 10 and 13 sampled changes of slope sign. No evidence here supports these rapid changes. The widths of these markers are unknown. [Curves](results/lkc_curves.csv) · [Withholding](results/lkc_summary.csv)

## 3. Direct comparison with a modern assessment

We traced the computed upper boundaries in [Dixon et al., 2024](https://doi.org/10.1016/j.molliq.2024.125056) at the same horizontal coordinates as the archived upper symbols. We used the [accepted manuscript](https://www.osti.gov/servlets/purl/3028744) and [supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx). The comparison is retrospective. Dixon used these experimental families in optimization and singled out Figures 6 and 8 as difficult sections. Study 38 was developed with access to the historical ledger. The scores cover selected diagrams and are not estimates of performance over all salts.

| Model on 42 primary markers | Pooled RMS | Mean of five section RMS values | Worst | Strict passes | Above 40 K |
|---|---:|---:|---:|---:|---:|
| Study 38 | 21.89 | 22.02 | 60.31 | 17 | 2 |
| Project SP | 21.28 | 22.59 | 57.89 | 12 | 2 |
| Dixon curve, approximate | 24.19 | 23.60 | 58.46 | 14 | 5 |

The primary set comprises Figures 8a, 8b and 10a–c. We restricted it after inspecting the records. Study 38 has a modest advantage in coverage and the average of section RMS values. **No robust overall winner emerges.** On removing 8a, Study 38 and Dixon give 20.90 and 19.65 K RMS. The largest Study 38 error and a large Dixon error occur at the same point, 751, approximately −60 and −55 K. A similar shared discrepancy of opposite sign occurs at 736. [Scores](results/scores.csv) · [Panel sensitivity](results/drop_panels.csv)

The project models share solids. Dixon uses its own pure functions and phase models, including two LiCsF₂ allotropes. For an additional diagnostic we selected five markers in the calculated LiF primary field and thirteen in the NaF field with the same nominal primary phase for all three assessments. Study 38 versus Dixon RMS is 29.25 versus 33.72 K for LiF and 26.63 versus 21.94 K for NaF. These are calculated phase assignments. Identical phase names still allow different standard energies. Attributing the differences to liquid interactions alone would require recomputing both liquids under shared pure and solid functions. [Phase subset](results/primary_crystals.csv)

**Composition sensitivity.** Figures 6a and 6b are retained separately. On 6a the supplementary liquidus label and the plotted heating triangle disagree at 14 mol% NaF. On 6b the caption gives LiF/CsF = 1.85 while the S5 composition gives 0.21/0.39. The latter refers to a DSC sample and cannot establish the composition of every historic marker. Interpreting 10d's 0.46 mol% as mole fraction 0.46 also requires an assumption. With that convention the 46 markers of Figures 8 and 10 give 21.15 K RMS for Study 38 and 23.37 K for Dixon. Pooling all 70 with the printed Figure 6 ratios gives 33.49 versus 26.40 K. Using the archived S5 convention gives 19.07 versus 26.40 K **if** the plotted curve represents those feeds. Neither 70-point ranking is decisive. [All readings](results/matched.csv)

**Digitization sensitivity.** Two vertical pixels each for the measured symbol and calculated line, plus two horizontal pixels propagated by local guide slope for Dixon or direct model recalculation for Study 38 and SP, give a primary RMS sensitivity range of 18.81–25.37 K for Study 38 and 18.77–30.06 K for Dixon. These are pointwise stress scenarios. They are neither confidence intervals nor experimental uncertainties. Common axis and source errors could be correlated.

**One clear numerical test.** At 10 mol% CsF in FLiNaK, S6 labels heating at 729.5 ± 3 K and cooling at 725.5 ± 3 K as liquidus. Study 38 gives 724.04 K, SP 752.65 K and Figure 11 approximately 747.3 K. Only the Study 38 cooling comparison falls inside the reported width. Both Study 38 errors are strictly below 10 K. The two readings share one feed. The 5 mol% Table 9 calculation checks the axis scale only. [Separate numerical comparison](results/quaternary.csv)

## Prior work and decision

The targeted search covered phase-equilibrium consistency, residual driving forces, convex interpolation and relative smoothness. [NIST phase-equilibrium validation](https://www.nist.gov/publications/algorithmic-framework-quality-assessment-phase-equilibrium-data) covers systematic cross-property checks. [CALPHAD residual driving forces](https://www.sciencedirect.com/science/article/abs/pii/S0364591624000476) already quantify phase stability. [Lu, Freund and Nesterov](https://arxiv.org/abs/1610.05708) develop relative curvature with a reference function. [Taylor, Hendrickx and Glineur](https://arxiv.org/abs/1502.05666) give constructive convex interpolation results. These are precedents for the ingredients. The candidate contribution is the quantitative link between a specified liquidus tolerance, competing crystals, a required directional response and a constructive test preserving binary and thermal properties. A targeted search cannot establish priority.

Before submission, obtain independent proof review and test on a previously unused, event-resolved series with assay and temperature uncertainties. Freeze the phase assumptions, shape checks and parameter limits before accessing that series. For a predictive-model claim, obtain machine-readable modern outputs or reproduce the assessed functions with common standards. For the methods claim, prioritize the strongest discriminating experiment, paired last-crystal identification and neutral-component activity measurements along the large predicted changes near 751 and 736.

## Reproduction

Run `sh replay.sh` in this directory with the existing project tree, Python, NumPy, SciPy, pandas, Matplotlib, Pillow, mpmath and a C++17 compiler. The run writes only local results and temporary build products. No source PDF or network is needed to replay the saved readings. To inspect pixels, use `python extract.py /path/to/accepted.pdf` with Poppler. The script verifies SHA-256 and prints candidate dark strokes. The curated line centers in [lines.txt](inputs/lines.txt) follow the upper boundary in [guides.txt](inputs/guides.txt), in the order of the archived [upper symbols](../../mathematical-thermodynamics/overlap36/inputs/iso_pixels.csv). Overlapping symbols use the neighboring line segments. Figure 11 uses 900 K at y=67 and 600 K at y=565 with line centers 317.5 and 320.5. The supplement checked locally had SHA-256 `65e25ce319f70f8d3acac0e8860d231095751903e800d96bfead11dc262cafef`. Figures are comparisons to published curves, without a database rerun.
