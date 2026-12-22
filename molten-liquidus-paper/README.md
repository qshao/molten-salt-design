# Constraints on salt activities from liquidus temperatures in molten alkali halide mixtures

Revised research draft for Qing Shao, Department of Chemical and Materials Engineering, University of Kentucky. December 22, 2026.

Read [the manuscript](manuscript.pdf) and [Supporting Information](supporting.pdf). The article asks how much the composition dependence of salt activity must change to accommodate historical liquidus temperatures at a common eutectic and mixing enthalpy. The two sodium fluoride branches give a particularly clear comparison. The article distinguishes the general stability criterion from the molecular descriptions of the salts. See the [graphical abstract](graphical.pdf) and [plain language summary](plain-language.md). The earlier crystallization study remains separate. See the [revision notes](REVISION.md), [manuscript audit](MANUSCRIPT_AUDIT.md) and [mathematical audit of Eq. 8a](STABILITY_AUDIT.md).

**SEAM** (pronounced “seem”) stands for **Strain and Entropy in Alkali Halide Melts**. Pages 8–14 derive the molecular model from cation mixing, the Sangster–Pelton assessment and the eutectic constraints. Equation 9a gives its Gibbs energy. Equation 8a applies more broadly to stable liquids at fixed enthalpy of mixing. The [notation section](manuscript.pdf#page=34) follows the main text on pages 34–36.

## Reproduce

The standalone calculator requires only Python. From the extracted paper directory run

    python calculator/liquid.py
    python calculator/liquid.py --panel alternative
    python calculator/liquid.py --panel archive
    python calculator/liquid.py NR-F 0.35186

For the complete article calculation use Python 3.13 with the pinned packages, Bash and a LaTeX distribution providing pdflatex, Latin Modern, microtype, setspace, cite, caption, booktabs, titlesec, needspace, placeins, etoolbox and hyperref. The original run used Python 3.13.11. Check the supplied files before regenerating them.

    sha256sum --quiet -c SHA256SUMS
    python3.13 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    bash run.sh

No remote service, commercial database or molecular simulation is needed for the calculation. The scripts run offline once dependencies are installed. To typeset only, run `bash build.sh manuscript supporting`. Different numerical libraries, TeX installations and fonts can affect final digits and file hashes. The verification in check.py works with rounded values and explicit tolerances.

## Data and calculation record

The calculator defaults to the 91 primary readings, yielding 9.13 K RMS, 23.48 K maximum and 76 deviations strictly below 10 K. The alternative command uses the other historical transcription. The archive command includes both. The [source ledger](results/ledger.csv), [primary states](results/primary_states.csv), [comparisons](results/panel_scores.csv) and [sensitivity tests](results/sensitivity.csv) accompany the article.

- [mechanism.py](mechanism.py) generates [the Table 7 calculations](results/mechanism.csv) for NaF–CsF. The three signed terms sum to the change in log activity of NaF. The full model determines the temperature. The shift is relative to Eq. 9 and error is calculated minus observed, both in K. The two rows marked common give activities at 40 mol% for Table 2 and carry no temperatures or errors. Run this script after conditional.py. The numerical checks read the printed table, compare derivatives by finite differences and verify the two contributions to the error beyond half the temperature difference at S07 and 68.
- [seam_check.py](seam_check.py) reads Table 1 from the manuscript, reconstructs the strain and entropy contributions and compares the thermodynamic properties with the calculator at 120 states. The full reproduction runs this check automatically.
- proof_audit.py checks a finite grid of 55,860 exact discrete cases, constructs continuous examples for Table S14, checks both saturation conditions and independently evaluates the S07–68 limiting pair. See results/proof_discrete.csv, proof_summary.csv, proof_states.csv and proof_pair.csv.
- stability.py evaluates Eq. 8a on both branches, checks its discrete construction against independent linear programs on 226 synthetic cases, and produces [stability.csv](results/stability.csv). A positive margin for every branch indicates strict compositional stability is possible. M is the interval lower bound even when the margin is negative. The adjustment is the largest absolute change in the initial projection made in the backward pass. The number of turns refers to the initial projection. Cases marked plotted use the plotted positions. All other NaF–CsF cases use 0.400 for 57 and 69 whenever retained.
- conditional.py reconstructs the curves in Figure 3 and the offsets on S17. See [conditional.csv](results/conditional.csv), [individual states](results/conditional_states.csv), [partial enthalpies](results/partial_heat_profiles.csv) and [strain contributions](results/reference_heat.csv). Partial enthalpy changes are in J/mol. A positive offset lowers Lipkina temperatures and raises the historical temperatures by that amount in K. The other scenarios retain the original temperatures. The 21-reading example omits only 68.
- The same script generates [Table 6](results/expanded_scores.csv) and [expanded states](results/expanded_states.csv) at plotted compositions. The 104 observations count the historical series once and add 13 NaF–CsF observations to the 91 primary ones. In expanded_scores.csv, low and high are the most negative and most positive signed deviations in K, respectively. Model strain denotes Eq. 9 and T adds the molecular entropy terms.
- selection.py verifies marker coordinates and source identities, separates the readings and provides the signed deviations for Table 3 and the comparisons in Tables 4–5. In primary_states.csv, T denotes SEAM. The original 101-entry results are preserved in states.csv, archive_steps.csv and archive_shifts.csv. The input files are unchanged. The original comparison calls the molecular result frozen.
- In ledger.csv, source_event and reported_crystal describe the published record. The assignment column describes how each event was used, and crystal gives the calculated equilibrium phase or eutectic. The notes flag uncertain symbols and separate arrests. Only Basin et al. provide a common ±2 K measurement error for 14 tabulated liquidus temperatures.
- sensitivity.py reconstructs the NaF branch calculations independently, tests the interval minima against linear programming, and computes Table S10 and both enthalpy examples. The common field assigns 57 and 69 to 0.400. The shift field applies to the Lipkina readings in K. M_at_Te measures half the variation of the NaF log activity correction at the eutectic temperature. TV_entropy is in J/(mol K). The heat bounds are in J/mol. The script prints the local slope comparison and the bounds without radial strain.
- The main entropy calculation uses a 24 K tolerance with two NaF–CsF readings assigned to 40 mol% NaF. See limits24.csv and profiles24.csv for Table 2 and Figure 1. The molecular comparison uses the original plotted compositions. Its maximum deviation rounded upward to 0.01 K gives the separate 23.48 K tolerance.
- source_effects.py computes series24.csv for the last two columns of Table 3. The hypothetical offsets in source_effects.csv and source_profiles.csv give Figure 4. Lower thermal events in lower_events.csv serve only to illustrate the separation of the series.
- alternatives.py generates the three examples in Table S11. In reference.csv, shifted.csv and recentered.csv the columns original_x and original_temperature preserve the transcription. The columns x and scenario_temperature give the values used for each sensitivity calculation. T is the calculated liquidus, and error is T minus scenario_temperature in K.
- caloric_limits.py computes the enthalpy bounds on S14. In caloric_limits.csv, activity_sufficient and general_sufficient refer to reversals of the log activity correction and entropy correction, respectively. The constant_H columns assume a temperature-independent partial enthalpy correction. The zero_at_eutectic columns also impose a zero partial enthalpy correction at the eutectic. A blank in the final column means attainment was not tested. angular.py computes the dependence of the NaF–RbF liquidus on the assumed stiffness.
- analysis.py reconstructs the SEAM liquid and its reference from calculator/constants.json. It solves each liquidus, checks the competing solid and integrates the partial heat of dissolution. See results/states.csv, steps.csv, profiles.csv and areas.csv. In states.csv, T is the corrected temperature, strain the reference, anchored the exchange-only modification to SP and two the two-direction alternative. Energy units are J per mole of neutral formula units. The SP column uses the archived reconstruction.
- bounds.py obtains the least variation by projection and checks each minimum with a linear program. The permitted intervals and a minimizing sequence are in results/witness.csv. These sequences are mathematical lower bounds and need not describe realizable liquids.
- evidence.py computes source omissions and composition perturbations from the original archive. The primary composition test is in shifts.csv and primary_shift.csv. threshold.py computes the tolerance at which a particular sequence ceases to force all four increments. heat.py bounds the effect of changes in partial enthalpy. A nonpositive critical value means that the selected inequalities cannot establish the result in that case. No probability is assigned to these perturbations.
- attainment.py checks the thermodynamic constructions for the NaF branches. The file results/attainment.csv reports the five cases. The coordinates, interpolated profiles and saturation temperatures appear in knots.csv, attained_profiles.csv and attained_temperatures.csv. The molecular model comparison excludes all these examples because they are constructed directly from temperature intervals.
- attainment.py also produces series.csv for the source comparison, tolerance.csv for the two projected sequences and turns.csv for the two NaF–CsF molecular expressions. For the hypothetical series shift, the reported temperatures in attained_temperatures.csv include the shift. All other rows retain the observations as transcribed.
- figures.py generates Figures 1–4, S1 and S2. graphical.py draws the 50 by 60 mm graphical abstract using the same NaF–CsF construction as Figure 1D. check.py verifies the principal numerical claims. The source files for both documents share style.tex. The article references are in literature.tex. The supplement includes extensions.tex for pages S16–S19.
- The archived comparison inputs include calculated temperature traces read from public diagrams. They carry graphical uncertainty. No licensed database evaluation was performed. The comparisons are retrospective. Consult the paper before interpreting the results as evidence for a microscopic mechanism.

## Optional check of two plotted symbols

The offline analysis uses the recorded alternative center positions for readings 57 and 69. To repeat the outline fits, obtain the [original Lipkina et al. Figure 6 JPEG](https://ars.els-cdn.com/content/image/1-s2.0-S0022311522003877-gr6_lrg.jpg) separately. The image is third-party material and is excluded from this package. The following command checks its hash before fitting the two outlines.

    python centers.py /path/to/l6.jpg

## Original records and reuse

The ZIP includes two earlier study archives under provenance. Unpack separately to inspect the original derivations, data sources, and generation scripts. The default run treats the inherited calculations as recorded inputs. It recalculates the article analysis. The historical studies have their own instructions. The package builder verifies the identity of every inputs CSV and the calculator data and numerical functions against those records. The command line adds the choice of historical transcription.

- molten-activity.zip contains molten-variational/theory.md, the thermodynamic and stability calculations, and original study records. See molten-activity/sources.md and molten-salt-design/history/mathematical-thermodynamics/overlap36/sources.md for observation provenance. The variational results supply range, shapes, caloric, pair_certificates, joint_stress, continuum and extremal_summary.
- molten-comparison.zip contains the extraction record in molten-comparison/sources.md, source hashes, scripts and separate comparison tables. Its results supply predictions, scores, tails, robustness and chart_shifts. Retain source notices. Third-party content remains subject to its original rights.

## Before journal submission

The author should verify the proposed interpretation, source assignments and AI disclosure, check for overlap with the earlier manuscript, and provide current correspondence details, funding, conflicts of interest and an approved data location. The [project repository](https://github.com/qshao/molten-salt-design) hosts the calculation records. The manuscript is a research draft.
