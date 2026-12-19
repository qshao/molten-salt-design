# Study 37 · Can the liquid predict the right solid reaction?

**Retain a selective exchange term on V12 for further tests in LiF–KF–CsF.** It recovers the reported sequence of one eutectic and one peritectic and reduces the RMS of 28 temperatures from 28.15 to 18.67 K. The remaining maximum is 50.01 K. Across the 391 historical comparisons the maximum is still 76.35 K, far above our 10 K target.

[Three pages of figures](liquidus.pdf) · [Source ledger](../overlap36/sources.md) · [Individual predictions](results/ledger.csv) · [All scores](results/scores.csv)

![LiF–KF–CsF liquidus sections](liquidus.png)

## Why test this term?

At a proposed three-solid equilibrium, solve for the three liquid chemical potentials that bring the precipitation drives of all three solids to zero. Allow the solid solution compositions to change as the chemical potentials change. Test that no other available solid has a positive drive. At each literature temperature, subtract the original JV12 potentials at the reported composition. The result is a diagnostic conditional on the assumed phases and their fixed free energies.

For the LiF–KF–CsF eutectic the required shifts in LiF, KF and CsF are +42, −1020 and +1340 J/mol. The peritectic gives +476, −1588 and +949 J/mol. The mean Gibbs corrections are only +41 and +76 J/mol, respectively. **A substantial change in the slope of the free energy along K–Cs exchange is needed even though its value is close.** The required changes in the CsF minus KF potential difference remain positive at each reported temperature shifted by ±10 K. These offsets are sensitivity tests. Numerical experimental uncertainty was unavailable for these contacts. See [chemical potentials](results/chemical_targets.csv).

For this fluoride triple, including when it occurs inside a larger mixture, use total cation mole fractions and add

    Δg / (RT) = f = 6 xLi xK xCs (xCs − xK).

Under independent sampling the probability of three different specified cations in the first three draws is 6 xLi xK xCs. The fourth draw contributes +1 for Cs, −1 for K and zero otherwise. We hypothesize an entropy difference between repeated occupancy by the two larger ions. The assumed sign and one-unit scale are empirical. The factor six counts permutations. No measured cluster population or quantum mechanism is implied. The choice followed the equilibrium diagnosis, so this is retrospective model development. A reversed sign and a rule summing the same expression over every triple sorted by ion size serve as controls.

The partial potentials are RT(∂ᵢf − 3f) because f is homogeneous of degree four in the fractions. The function is smooth, preserves pure and binary Gibbs energies and all active binary potentials, and gives zero added enthalpy and heat capacity at fixed composition. A missing ion’s infinite-dilution potential can change. Count one extra amplitude beyond the eight V12 or nine JV12 choices of Study 36, fixed at +1 here. The choice of triple and functional form adds model-selection flexibility. There was no continuous liquid parameter fit or molecular simulation.

## Separate the reaction from the temperature at a specified composition

The reference values come from [Dixon et al., Table 7](https://doi.org/10.1016/j.molliq.2024.125056), measurements attributed there to Bukhalova and Sementsova. Compositions are mol% in LiF, KF, CsF order. The terms “eutectic” and “peritectic” refer to the calculated reaction at the model’s own invariant point.

| Reaction reported | Reported T and composition | V12 | V12 with selective exchange |
|---|---|---|---|
| Eutectic | 661.2 K · 45.5, 30.0, 24.5 | 652.19 K · 45.65, 23.09, 31.26 | 653.89 K · 45.74, 28.76, 25.50 |
| Peritectic | 675.2 K · 37.0, 27.5, 35.5 | Second eutectic at 662.60 K · 38.25, 18.84, 42.91 | Peritectic at 675.22 K · 38.69, 25.72, 35.59 |

At the reported eutectic composition the upper temperature goes from 698.80 to 661.77 K. At the reported peritectic composition the corrected upper temperature is 700.77 K. A peritectic arrest can occur below the liquidus. The near coincidence of invariant temperatures gives no basis for claiming 0.02 K predictive accuracy.

For the second reaction, write the liquid composition as a linear combination of KF, Cs-rich (Cs,K)F and LiCsF₂. The coefficient of (Cs,K)F changes from +0.0548 to −0.0367, putting it on the reactant side with liquid upon cooling. The other two solids have negative precipitation drives at the calculated contact. [Twelve initial states per three-solid combination](results/multistart.csv) recover the same two feasible contacts for each of JV12 and the two selective extensions. This search covers all ten triples from the five available solid branches. Additional phases and disconnected solutions remain possible. In particular, the single LiCsF₂ branch limits the interpretation of the polymorphic transition.

The reaction changes when the term’s amplitude crosses about 0.655 on V12 or 0.684 on JV12. Both temperatures remain within 10 K at amplitudes 0.75, 0.90, 1.0, 1.10 and 1.25. At 0.5 the second reaction is again a eutectic. See [sensitivity](results/sensitivity.csv) and [invariant solutions](results/invariants.csv).

## Shape, uncertainty and first solids

The eight fluoride sections include 70 upper markers from [Dixon et al., Figs. 6, 8 and 10](https://www.osti.gov/servlets/purl/3028744). Sections 4.3.1–2 say the authors displayed the most discrepant sections for two systems in their assessment. These are selected stress cases and some event assignments remain uncertain. The other 16 ternary records alone give JV12 RMS 31.69 K and a 63.01 K maximum. Sparse quaternary data cannot establish an advantage with more cations.

- V12 with exchange agrees with **43 of 45** resolvable slope directions, versus 41 for V12. Only three of 54 three-point bends have a resolved sign, and both models match two. The slope sign still fails on 8a between 40.43 and 43.02 mol% LiF, and on 10a between 18.24 and 20.30 mol% NaF.
- At fixed KF/LiF = 0.5385 in Fig. 8b the lowest marker is at 27.67 mol% CsF. The model minimum moves from 28.72 to 27.51 mol%. The [predicted first solid](results/switches.csv) between 27.51 and 40.16 mol% CsF becomes LiCsF₂. The model also has a shallow maximum near 36.09 mol% and another minimum near 40.16 mol%, about 3.7 K apart. Current data provide little resolution of that feature. A branch change can generate a physical cusp. Positive liquid curvature alone cannot validate a phase boundary.
- On the two Fig. 8 cuts, favorable reading shifts give 12.18 K RMS and 33.88 K peak for V12 with exchange, with 18/27 passing. The nominal 28-point system score additionally includes the tabulated eutectic. The reading bounds treat marker and axis positions as uncertain by two pixels. They do not describe experimental standard deviations.
- For each ordered pair or triple, test the sign of the divided difference over the coordinate boxes. Positive spacings make its numerator multi-affine, so corner checks bound the sign. Compare with the prediction at the center compositions. Magnitudes in [differences](results/differences.csv) are K/mol% and K/(mol%)². A bend across a phase change measures a discrete turn. Independent shifts of axes can overstate reading uncertainty. The separate [reading test](results/reading_scores.csv) takes the smallest gap to the vertical interval at three horizontal positions. It does not optimize continuously.
- A 241-point grid spans each observed horizontal range. Refine changes of the leading phase by equal-drive roots. [Smooth extrema](results/smooth_turns.csv) use same-phase neighbors and are approximate. Sparse sampling can miss narrow branches. A section minimum need not be a ternary invariant.
- Fig. 6 retains Study 36’s S5 ratios. The printed 6b ratio raises JV12 RMS from 20.35 to 68.01 K. [Alternative readings](results/axes.csv) and [three NaF–KF–CsF eutectic reports](results/nkc_alternatives.csv) are kept separate.

## Transfer tests and decision

| Model | 391 RMS, K | Maximum, K | Below 10 K | Ternary passes / 86 | Quaternary passes / 3 |
|---|---:|---:|---:|---:|---:|
| SP extension | 18.26 | 97.94 | 256 | 22 | 0 |
| V12 | 16.87 | 76.35 | 228 | 24 | 0 |
| V12 + selective exchange (Vlocal) | 15.89 | 76.35 | 237 | 32 | 1 |
| JV12 | 16.69 | 73.74 | 224 | 22 | 2 |
| JV12 + selective exchange (local) | 15.67 | 73.74 | 229 | 28 | 1 |
| JV12 + reversed sign (reverse) | 18.67 | 81.92 | 228 | 27 | 1 |
| JV12 + every ordered-by-size triple (global_rule) | 15.73 | 62.64 | 223 | 22 | 1 |

The all-triple rule improves the largest error, but passes fall from 19 to 13 among the 58 other ternary points and its NaF–KF–CsF eutectic moves farther from the primary composition. On LiF–KF–CsF, SP has a lower maximum than Vlocal (42.86 versus 50.01 K). The 391 readings share sources and are not independent validation. They exclude extra diagnostic comparisons such as the peritectic. The same solid choices apply throughout.

At 10 mol% CsF in FLiNaK, Vlocal gives 726.52 K, within the ±3 K intervals of both [Dixon S6](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx) heating and cooling. At 10 wt% (2.93 mol%), the [INL endset](https://inldigitallibrary.inl.gov/content/uploads/50/2026/04/Sort_111146.pdf#page=12) error is +13.52 K. Between these two mixtures the predicted temperature falls by 13.05 K while the measured upper values rise by 3.45 K across protocols. The 5 mol% [Sprouster XRD patterns](https://doi.org/10.1021/acsaem.2c00544) show solids at 443 °C and complete melting by 519 °C. We use those observations as a broad bracket only, outside the 391 comparisons. The quaternary chloride remains 22.16 K low. See [transfer](results/transfer.csv).

**Suggested discriminating measurement.** At 42.25 mol% LiF, 22.75 mol% KF and 35.00 mol% CsF, V12 predicts KF first at 671.6 K. Vlocal predicts LiCsF₂ at 701.5 K, close to the SP phase prediction. Record the phase identity and disappearance temperature under one controlled thermal protocol. The available marker near 35.1 mol% is about 691.5 K and does not establish which crystal appears. [Predictions](results/discriminator.csv)

## Reproduce

Keep the two sibling directories together. The ZIP contains the study and the subset of Study 36 needed for this calculation. With Python 3.13 and the [pinned packages](../overlap36/requirements.txt), run from the extraction root

    sha256sum --check --quiet SHA256SUMS
    bash liquidus37/reproduce.sh

The scripts use local inputs only. They re-evaluate all nine formulas, check five historical scores, compare the chemical potential and Hessian against numerical derivatives, check reaction balances, test the new rules on a composition grid at six temperatures from 450 to 1500 K and scan the 89 larger-mixture cases for additional freezing crossings (25 K spacing). All sampled liquid curvatures are positive. This is a finite search. No global certificate is implied. These temperature measurements alone cannot validate the identities of the incipient crystals.

Results are in [results](results/). The formulation and phase codes follow [Study 36](../overlap36/theory.md). L, N, K, R and C denote Li, Na, K, Rb and Cs. For these fluoride figures LN, NK and KC denote Na-rich, K-rich and Cs-rich solid solutions. LC denotes LiCsF₂. All residuals are predicted minus reported. A pass requires absolute error strictly below 10 K.
