# Revision record for the liquidus manuscript

## Molecular interpretation of the liquidus

Pages 27–32 now explain the positive strain contribution on each branch, the opposite effects of angular restriction and relaxation on the eutectic slopes, and the limitations of an entropic interpretation. Table 7 resolves the NaF activity correction into the three contributions in Eq. 10b. The discussion examines the maximum error for both choices of the number of released directions and separates the contribution of the SEAM temperature shift from the conflict between the reported temperatures at S07 and 68. The added calculation uses the same 104 readings and unchanged model parameters.

## Abstract and thermodynamic interpretation

The abstract states the curvature condition separately from the molecular assumptions. It explains how SEAM extends the Sangster–Pelton assessment and how its entropy terms change liquidus slopes at fixed eutectic and enthalpy of mixing. The numerical comparisons isolate the contribution of those terms by comparing Eqs. 9 and 9a for each set of readings (Tables 4 and 6).

## SEAM and notation

Pages 8–14 derive Strain and Entropy in Alkali Halide Melts (SEAM, pronounced “seem”). Equation 9a distinguishes the model from the reference in Eq. 9. Table 1 shows the strain coefficient and the eutectic thermodynamic factors. Earlier Tables 1–5 are now Tables 2–6. Pages 34–36 collect the symbols, units and conventions. The site count on S5 is displayed to four decimal places and evaluated at full precision. The input data, model coefficients and numerical predictions are unchanged.

## Thermodynamic interpretation and presentation

The [editorial and layout audit](MANUSCRIPT_AUDIT.md) describes the present revision. The main article now explains why the stability test can be made before choosing the functional form of a correction. It distinguishes this result from the molecular interpretation of the salt mixtures. The conclusions retain the separate comparisons of 91 and 104 observations. The calculation inputs, model functions and fitted or prescribed parameters are unchanged.

## Fourth review and proof audit

The central question remains how much the salt activity must change to accommodate liquidus temperatures at fixed pure standards, eutectic and mixing enthalpy. The original molecular equations and coefficients are unchanged. The article reports retrospective agreement. Some reference properties and model forms already use the phase diagrams.

## Subsequent scrutiny of Eq. 8a

The [audit](STABILITY_AUDIT.md) gives the hypotheses, proof checks and scope of the result. S16 now defines the interpolation explicitly and S19 provides its positive lower bound, Table S14 and the near-limiting mean thermodynamic factor. The pure endpoint handling in bounds.py now intersects reported temperatures with their fixed melting points.

## Revisions following the fourth review

1. **Stability and attainment.** Equation 8a and page S16 give a necessary and sufficient condition for a compositionally stable liquid to attain the least variation, at fixed mixing enthalpy under the two-pure-crystal assumptions. The condition restricts a fall in log activity correction between every pair of compositions. We checked both branches, compared analytic integrals with quadrature and compared 226 discrete test problems with independent linear programs. The general argument relies on unrestricted smooth interpolation between the observations. It imposes no separate molecular form.
2. **Individual phase observations.** Table S13 identifies reading 68 as decisive for the intervening entropy maximum in NaF–CsF. Omitting it permits one minimum and lowers the least variation from 0.7275 to 0.2538 J/(mol K). The 24 K tolerance is a choice for the analysis. Opposing hypothetical shifts first allow two reversals at 3.533 K per series and one reversal at 4.639 K per series. All original temperatures remain in the primary analysis.
3. **Caloric interpretation.** The 141.76 J/mol optimum applies to NaF at unchanged entropy relative to Eq. 9. Figure 3 and S18 show CsF excursions of 1203, 427 and 228 J/mol at that same NaF optimum. Removing strain changes the reference and raises the lower requirement at reading 55 to 379 J/mol. We make no claim of simultaneous optimality for the two salts.
4. **Comparison with the additional series.** Table 6 uses the same reference at all compositions. For all 104 readings the RMS deviation falls from 13.32 to 12.76 K while the largest deviation rises from 42.01 to 45.00 K. Among 35 NaF–CsF readings, S07 and 68 set the strict limiting tolerance of 28.3764 K at fixed mixing enthalpy over 600–1300 K. This numerical limit depends on the transcription. Its difference from the monotonicity limit of 28.31 K is below the graphical resolution.
5. **Statistical and experimental assumptions.** S18 explains the first-order Markov assumption, limiting activities and variance calculation. S10 identifies experimental protocol details that could not be verified from the accessible measurements. S15 gives diagram identifiers. The 10 K target is illustrative. Figure 4 shows hypothetical temperature shifts.
6. **Scope.** The original question and title are retained. Interpolations constructed from the temperature intervals are excluded from molecular performance comparisons. No additional measurements or molecular simulations were introduced.

## Earlier changes following the third review

1. **Activity and entropy.** Equation 9 defines the reference liquid. The two NaF mixtures require nearly the same minimum total variation of the NaF partial molar excess entropy correction at 24 K. The correction equals the full partial molar excess entropy in NaF–CsF only. Figure 1 and Table 2 show how the order of the activity limits determines the extrema. The example on S13 changes the reference entropy while preserving the eutectic and enthalpy.
2. **Temperature scales.** The primary entropy calculation assigns 57 and 69 to 40 mol% NaF. Their intervals at 24 K overlap by 0.765 K. The pair alone requires 23.62 K with the original symbol centers or 23.28 K with the alternative centers. Table S11 verifies that a stable liquid satisfies all 22 intervals at 23.48 K with the alternative centers. Figure 4 illustrates why hypothetical opposing 5 K shifts permit one minimum. We have made no calibration change.
3. **Enthalpy.** At fixed entropy, reading 55 sets a lower bound on the largest change in NaF partial molar enthalpy along the branch. A stable liquid attains 141.76 J/mol for the 24 K comparison. The CsF change reaches 1203.37 J/mol in this construction. Equation 11 and S14 distinguish this result from sufficient conditions for retaining three reversals in log activity and entropy on the eutectic isotherm.
4. **Molecular interpretation.** The text defines reversals, gives the formula-unit convention for concentration fluctuations and quantifies how the stiffness assumption affects O5 and O6. Omitting O6 from the [preliminary Oak Ridge diagram](https://digital.library.unt.edu/ark:/67531/metadc1016322/m2/1/high_res_d/4234144.pdf#page=29) leaves a maximum reference deviation of 23.01 K in NaF–RbF. The phase data alone cannot identify a specific local arrangement.
5. **Experimental record.** The ledger now distinguishes the reported event, reported crystal, interpretation and calculated phase. Basin B7 is a KCl liquidus at 630.15 K. The separate arrest at 625.15 K is excluded. The additional NaF–CsF series retains S08 and S11 with an overlap warning. Its maximum deviation of 45.00 K is in the conclusions. The calorimetry sources on S11 include the full Capelli citation.
6. **Presentation.** The results open with the thermodynamic inference. Figures 1–3 accompany the relevant discussion. Figure S1 shows all mixtures and Figure S2 compares deviations from published diagrams. Tables use consistent headings and units. The manuscript and supplement share typography and use embedded fonts.

## Origin and selection of the measurements

The [ledger](results/ledger.csv) records 114 entries with their original identifiers. No observations were averaged or recalibrated. The crystal column is a model assignment. Temperature is in K and x is the mole fraction of the first salt. The 14 Basin liquidus temperatures share the same reported ±2 K measurement error. Blank widths indicate that comparable information is unavailable.

- The primary comparison uses 91 entries. In NaF–CsF, IDs 52–63 are resolved upper circles in [Lipkina et al., Figure 6](https://doi.org/10.1016/j.jnucmat.2022.153901). IDs 64–73 are the historical Deadmore and Machin squares in the same diagram. Retaining this version puts both series on the same axes. The choice also gives the higher RMS deviation of the two 91-reading selections. Lower events, endpoints and a crowded circle near 0.77 CsF were excluded. Only the L6 rows in the preserved marker files enter this comparison.
- The alternative selection replaces 64–73 with 74–83. [Sangster and Pelton, Figure 7](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=10) labels these symbols Ref. 49. The [bibliography on p. 559](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=52) identifies [Deadmore and Machin](https://doi.org/10.1021/j100835a502). We follow the figure and bibliography despite a conflicting reference in the text. The study overlaps even though individual symbols cannot all be matched reliably. The historical CsF melting point differs from the adopted standard by 23 K. We apply no empirical temperature adjustment.
- S01–S13, attributed to Samuseva and Plyushchev in [Dixon et al.](https://doi.org/10.1016/j.molliq.2024.125056), remain separate. The expanded comparison combines them with the 22 primary NaF–CsF readings. The Dixon curve and symbols come from the same diagram and may have correlated reading errors.
- The ten LiF–KF readings, IDs 35–44, are the upper Aukrust et al. symbols in [Sangster and Pelton, Figure 2](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=8). The original extraction omitted the ambiguous marker near 0.52 LiF on the 492 °C line. The scripts replay all ten pairs of coordinates as well as all 22 pairs from Lipkina Figure 6 using the original marker locations and axis calibrations. This verifies transcription from recorded pixels. Classification of thermal events remains an interpretation of the published diagrams.

## Changes in the results

| Readings | Molecular RMS / maximum (K) | FTsalt diagram (K) | SP reconstruction (K) | Molecular below 10 K |
|---|---:|---:|---:|---:|
| Primary 91 | 9.13 / 23.48 | 11.8 / 34.9 | 12.41 / 37.13 | 76 |
| Alternative 91 | 8.37 / 23.41 | 11.1 / 34.9 | 11.88 / 37.13 | 80 |
| Original 101, with overlap | 9.26 / 23.48 | 11.8 / 34.9 | 12.23 / 37.13 | 83 |
| NaF–CsF 22 | 14.01 / 23.48 | 17.2 / 34.9 | 17.34 / 37.13 | 11 |
| NaF–CsF 35 | 19.76 / 45.00 | 19.8 / 36.7 | 20.56 / 42.17 | 13 |

The decrease in squared error from the strained reference depends strongly on O6 and 68. They account for 54.7% of the decrease across 91 readings. O6, 68 and 79 accounted for 60.05% across the original 101. The expanded NaF–CsF comparison gives 19.65 K RMS and 38.40 K maximum for the Dixon curve. Its RMS, that of FTsalt and that of the molecular model are too close for a reliable ranking from diagrams. The molecular maximum is the largest of the three.
