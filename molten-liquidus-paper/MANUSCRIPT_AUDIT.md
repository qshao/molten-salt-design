# Manuscript and Supporting Information audit

**Study**  Constraints on salt activities from liquidus temperatures in molten alkali halide mixtures

**Scope**  Editorial and numerical checks of the revised manuscript and supplement. This is an internal review. It does not independently verify the original laboratory observations or establish priority over every published consistency test.

## Thermodynamic argument

- Pages 2–3 place the question in the context of phase equilibrium data assessment. Kang and coworkers compared related thermodynamic properties. Fernández and coworkers applied Gibbs–Duhem tests to coexisting fluid phases. Cunico and coworkers combined limiting conditions and activity coefficient regression for solid–liquid equilibria. References 10–13 identify the four articles.
- Pages 5–7 separate the minimum variation implied by the temperature intervals from the existence of a Gibbs energy that attains it. Equation 8a requires every ordered pair on each branch to satisfy a strict inequality. The interpolation and saturation arguments are on S16 and S19. See the [proof audit](STABILITY_AUDIT.md).
- The criterion concerns a simple binary eutectic with two pure crystals, fixed standards and mixing enthalpy, positive dissolution enthalpies and a compositionally stable reference. It extends to molecular mixtures under those conditions. Solid solutions and intermediate compounds require different equilibrium constraints. Positive composition curvature alone does not establish all forms of stability.
- At fixed enthalpy, the two NaF entropy minima refer to 22 readings, a 24 K tolerance and a common composition of 40 mol% NaF for 57 and 69. One historical reading determines whether the intervening maximum is required. The alternative 141.76 J/mol optimum applies to the NaF partial molar enthalpy at fixed entropy. The local ionic arrangements remain hypotheses.

## Molecular model and notation

Pages 8–14 distinguish the assessed excess functions from the strain, exchange and entropy contributions in SEAM. [The equation check](seam_check.py) compares the printed values in Table 1 with the calculated values. It reconstructs the contact strain by direct minimization and checks Eqs. 9a, 10, 10a and 10b against the calculator, including 120 comparisons of the mixing Gibbs energy, enthalpy and excess entropy. It uses the same physical constants. This checks implementation and transcription, without testing the molecular hypotheses against new observations.

The notation on pages 34–36 covers the main article, including figure and table labels. In Figure 1 the integral of ΔΓ divided by the NaF mole fraction is taken over mole fraction. The notation distinguishes the salt activity from the lower activity correction bound, and the partial enthalpy of dissolution from a change relative to the reference liquid.

## Results and uncertainty

The difference between readings S07 and 68 is 56.622 K using the transcribed values. A strictly rising liquidus must miss one by more than half that difference at the plotted compositions. The stricter limit at fixed enthalpy is an excluded infimum of about 28.3764 K over 600–1300 K. Its separation from the monotonicity limit is below the resolution of the diagrams. Table S14 uses a common composition for 57 and 69. The limiting pair is unchanged at the original coordinates.

| Check | Evidence |
|---|---|
| Molecular contributions to NaF activity | [Term contributions and saturation temperatures](results/mechanism.csv), Table 7. The common composition is reserved for the activity comparison. |
| Temperature intervals, entropy reversals and alternative enthalpy | [Caloric bounds](results/caloric_limits.csv), [entropy limits](results/limits24.csv), Tables 2 and S10–S13 |
| Strict stability and the competing crystal | [Limiting pair](results/proof_pair.csv), [branch calculations](results/proof_summary.csv), Table S14 |
| Primary and expanded samples | [Observation ledger](results/ledger.csv), [RMS and maximum deviations](results/expanded_scores.csv), Tables 4–6 |

The calculation checks the partial molar strain expression at 99 compositions per mixture. The checks also reproduce both eutectic slope ratios, verify Table 7 against the term contributions and compare their sum with a direct numerical derivative. Recomputing all 104 temperatures with two and three released directions places the largest errors at S03 and S07 respectively. Half the observed temperature drop, half the calculated rise and the absolute mean offset sum to the maximum error for the pair S07 and 68. These contributions describe the transcribed points and the model at their plotted compositions. They do not partition measurement uncertainty.

The 10 K target and the 24 K tolerance are choices for analysis. Measurement error is available for the 14 tabulated LiCl–KCl readings from Basin and coworkers. The RMS comparisons are retrospective. The expanded sample increases the largest absolute error from 42.01 K for the reference to 45.00 K for the molecular description.

## Presentation and reproducibility

The title and central question are unchanged. The manuscript uses 12-point double-spaced text, with smaller captions and references. The abstract contains 147 words counting units separately. The [plain language summary](plain-language.md) contains 208 characters. The [graphical abstract](graphical.pdf) is 50 by 60 mm and shows the entropy curve of least variation in Figure 1D. Its three marked compositions come from Table 2. The limits on abstract length and the graphical dimensions follow the [AIChE Journal instructions](https://aiche.onlinelibrary.wiley.com/hub/journal/15475905/homepage/forauthors.html).

The 38 manuscript pages and 19 supplement pages were rendered for layout review. The 4 figures and 7 tables in the article and 2 figures and 14 tables in the supplement occur in numerical order. The 27 bibliography entries follow first citation. Equation 8a has a separate PDF destination from Eq. 9. The angular variable in Eq. 10 is λ, distinct from the logarithmic composition coordinate in Eq. 8a. The final LaTeX logs have no unresolved citations, duplicate destinations or overfull boxes. Fonts are embedded. The copyable PDF text includes the integral and summation signs.

The [reproduction instructions](README.md#reproduce) rebuild the 53 numerical tables, figures, graphic and both documents. The original digitization image is distributed separately by the publisher. The optional symbol-center analysis uses its previously recorded results. Author confirmation of declarations, interpretation and submission details remains outstanding.
