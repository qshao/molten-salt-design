# Published liquidus calculations for five binary molten salts

Literature and numerical comparison, 22 December 2026

The paper uses the 56 observations marked `ordered` in the original records. The archived calculation label `DFT-informed` corresponds to DFT-SEAM. See [the paper tables](../results/paper_summary.csv) and [measurement sources](order_decisions.csv).

## Comparable temperature deviations

All entries give RMS / maximum absolute deviation in K. Each row uses the same measured compositions for every equation. Figures are approximate to the precision of the plotted curve. Displayed hundredths for our equations and Sangster–Pelton indicate numerical reproducibility only.

| Mixture | Readings | DFT-SEAM (ours) | Sangster–Pelton | FTsalt | Other published comparison |
|---|---:|---:|---:|---:|---|
| LiCl–KCl | 14 | 2.88 / 7.38 | 10.61 / 19.90 | 9.0 / 16.3 | Basin equations 2.28 / 5.20, Sridar 9.5 / 18.5 |
| LiF–KF | 10 | 5.13 / 8.32 | 5.50 / 13.08 | 5.3 / 12.1 | Glazoff (SALT1) 8.7 / 19.8 |
| NaCl–CsCl | 6 | 5.66 / 8.51 | 5.93 / 9.01 | 6.2 / 9.3 | Alders dissertation 11.9 / 17.0 |
| NaF–CsF | 12 | 5.07 / 9.55 | 19.03 / 37.13 | 17.6 / 34.9 | Lipkina 11.2 / 20.9, Dixon 17.0 / 34.1, JRCMSD 24.0 / 42.4 |
| NaF–RbF | 14 | 6.73 / 9.96 | 12.57 / 35.85 | 11.2 / 32.5 | Yin 10.3 / 31.3 |

The temperatures in the article use the two newer experimental series and the composition ordering described in the experimental section. Files with other source selections document the earlier analysis. The [Lipkina et al. calculation](https://doi.org/10.1016/j.jnucmat.2022.153901) has an RMS deviation of about 11.2 K and a maximum of 20.9 K on their 12 observations.

[Basin et al. (2008), pp. 1509–1510](https://xylenepower.com/LiClKClEutectic.pdf) provided two branch polynomials based on their own measurements. Their temperatures come directly from the printed coefficients, with KCl in mol percent and Celsius converted to kelvin. Their equations reproduce the data used to obtain them. They do not supply a general Gibbs energy for other salts. On all 35 LiCl–KCl readings the Basin RMS rises to 7.67 K versus 6.90 K for our model. The maximum is about 23 K for both.

For LiF–KF and NaCl–CsCl the small differences in RMS from existing assessments do not establish a meaningful advantage given the limited observations, digitization and unknown experimental errors. The first table combines several sources in the last column. They cannot be treated as a single transferable model.

## Closest molecular precedents

[Davydov and Tkachev (2021)](https://doi.org/10.1134/S003602952108005X) and [Davydov and Elterman (2024)](https://doi.org/10.1016/j.molliq.2024.125655) used thermodynamic perturbation theory with a charged hard sphere reference and polarization contributions. These papers directly address how ion size and induced dipoles affect solid–liquid equilibrium. The 2024 paper considers both calculations with and without an equation of state (EoS).

| Source | System | Approximate RMS / maximum in K on the selected observations |
|---|---|---:|
| 2021 Fig. 2 | LiF–KF | 44 / 80 |
| 2021 Fig. 4 | NaF–CsF | 76 / 122 |
| 2024 Fig. 1 without EoS | NaF–CsF | 78 / 124 |
| 2024 Fig. 1 with EoS | NaF–CsF | 143 / 221 |
| 2024 Fig. 3 without EoS | NaCl–CsCl | 80 / 107 |
| 2024 Fig. 3 with EoS | NaCl–CsCl | 35 / 62 |

These are new comparisons made here from published figures. The 2024 symbols are sparse and interpolation is needed. The authors' statements about relative eutectic errors measure a different quantity. Their treatment also undertakes to calculate pure melting temperatures and the position of the eutectic. In NaF–CsF, Fig. 1 labels pure NaF at 1306 or 1175 K and the eutectic at 986 or 828 K. Our pure standard yields 1269 K and the constrained eutectic is 883 K. Much of the difference is already present in the reference state and invariant. The comparison cannot isolate the accuracy of the polarization contribution. [DeFever and Maginn (2021)](https://doi.org/10.1021/acs.jpca.1c06107) likewise demonstrate the importance of errors in pure melting temperatures for polarizable-ion simulations of LiCl–KCl.

## Further assessments identified

- [SGTE SALT](https://www.sgte.net/en/sgte-molten-salt-database-salt) lists all five systems and uses a two-sublattice ionic liquid description. Its FACT origin makes assessment overlap possible. A calculation with one SALT1 diagram does not test the entire database.
- [ORNL MSTDB-TC v4.0](https://mstdb.ornl.gov/data-tc/) lists KCl–LiCl, KF–LiF, CsCl–NaCl and CsF–NaF. NaF–RbF is absent from that inventory. The [access procedure](https://mstdb.ornl.gov/about/) requires membership. We made no claim to have run those files.
- [Beneš, van der Meer and Konings (2007)](https://publications.jrc.ec.europa.eu/repository/handle/JRC37150) treated NaF–RbF within a quaternary system. [Beneš and Konings (2008)](https://doi.org/10.1016/j.calphad.2007.07.006) included LiF–KF and NaF–CsF using a modified quasichemical description with quadruplets. The JRCMSD result in our table refers specifically to the version plotted by Lipkina.
- [Wang et al. (2014), Fig. 10 and Table 7](https://doi.org/10.13374/j.issn1001-053x.2014.12.014) combined first-principles results, thermochemical information and phase equilibria with Redlich–Kister descriptions of LiF–KF. The reported 763.94 K eutectic alone cannot determine liquidus accuracy. First-principles inputs to salt thermodynamics have clear precedent.
- [Hao, Sridar and Xiong (2023)](https://doi.org/10.1016/j.molliq.2023.121869) reassessed the LiCl–KCl binary within a multicomponent study using SSUB pure-salt functions. [Alders et al. (2026)](https://doi.org/10.1021/acs.jpcb.5c08178) report a NaCl–CsCl reassessment. The earlier numerical comparison uses the Alders dissertation. We have not counted the related journal article as an independent numerical result.

The search covered the named binaries in either formula order, liquidus, phase equilibrium, polarization, molecular simulation, first-principles, perturbation theory and CALPHAD, plus database inventories. We scored accessible, identifiable curves across the experimental range. Several sources provide no usable matched calculation in this review. The results establish no global ranking.

## Reproduction and limits

Run `python -S compare.py` in this directory. The standard library suffices. Run `python verify.py` with NumPy and SciPy for an independent interpolation and arithmetic check. Included inputs are unchanged copies of the paper's dft_readings.csv and order_decisions.csv. The [earlier extraction log](prior_sources.md) documents inherited FTsalt and individual assessments. Its reproduction commands refer to the original molten-comparison directory. The baseline SP comes from the project's reconstruction of [Sangster and Pelton](https://doi.org/10.1063/1.555803). Filenames in [prior_sources.sha256](prior_sources.sha256) refer to the original source files.

[New knots](knots.csv) were traced in native pixel coordinates, origin at top left, and linearly interpolated within each curve. The equations, coordinates and conversion factors appear in [compare.py](compare.py). [Sensitivity](sensitivity.csv) gives results under shape-preserving cubic interpolation and under vertical shifts of up to two pixels on the calculated boundary. The latter columns bound RMS for that particular perturbation. Neither exercise includes thermometer error, errors in compositions or systematic assignment errors.

- [Lipkina Fig. 6](https://ars.els-cdn.com/content/image/1-s2.0-S0022311522003877-gr6_lrg.jpg). Use the dashed calculation and solid JRCMSD line. Columns 236.5 and 2101.5 span zero to one CsF. Rows 19.5 and 1321.5 span 1300 to 800 K. Interpolate through gaps in dashes and obscured strokes. Where curves nearly coincide use common centers of unresolved strokes. A two-pixel vertical shift gives 10.6–11.8 K RMS for Lipkina on its 12 readings. Error counts near 10 K are particularly sensitive to the line position.
- [2021 Fig. 2](https://media.springernature.com/full/springer-static/image/art%3A10.1134%2FS003602952108005X/MediaObjects/11505_2021_10783_Fig2_HTML.gif) and [Fig. 4](https://media.springernature.com/full/springer-static/image/art%3A10.1134%2FS003602952108005X/MediaObjects/11505_2021_10783_Fig4_HTML.gif). The solid calculation is distinct from the dashed FactSage curve. Columns 56 to 384 span 0 to 100 mol percent KF or NaF. Rows 10 to 235 span 450 K. We used printed labels at pure and eutectic compositions.
- [2024 Fig. 1](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224017148-gr1_lrg.jpg) and [Fig. 3](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224017148-gr3_lrg.jpg). Rows 58 to 982 span 1400 to 600 K or 1200 to 600 K. The blue squares omit the equation of state and green squares include it. The larger spacing and touching markers near the minima limit precision. We used center rows on the nominal 10 mol percent grid and the authors' labeled endpoint and eutectic coordinates. The [hashes](figures.sha256) identify the downloaded files in the order Lipkina, 2021 Figures 2 and 4, and 2024 Figures 1 and 3. Source images are excluded.
