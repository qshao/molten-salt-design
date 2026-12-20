# Consistency review of the article and Supporting Information

## December 20 audit

The article and SI identify [7df7389](https://github.com/qshao/molten-salt-design/tree/7df73893eb862d73bc293dbd2b3cca57868ba39a) as the calculation revision. The earlier link led to a version that did not include the five-binary comparison. The revised SI uses the same first-salt mole fraction and component indicators as the article. The heat of fusion in S10 is the mole-fraction weighted sum of the two dissolution enthalpies. These editorial changes leave the calculated temperatures and activities unchanged.

The [independent equilibrium check](../tools/check_article.py) reads the fusion coefficients in Tables S1 and S20, checks the expressions in Table S21, then differentiates the excess Gibbs energy using a complex composition increment. For 202 calculated states at literature compositions and 10 equimolar states, the largest chemical potential difference from the two candidate crystals vanishes to within 0.000001 J/mol and the selected crystal agrees with the recorded phase. At 10 eutectics both differences vanish to this tolerance. This is a numerical residual for the stated equations. It carries no implication for the accuracy of the measurements.

The webpage includes the same 101 recorded points, five eutectic comparisons and 322 calculated states for the separate KCl case. Browser checks covered 320, 390, 790, 900 and 1440 pixel widths, all five salt selectors, the literature overlay and both KCl displays. See the [reproduction record](REPRODUCTION.md#hosted-verification) for the unresolved x86-64 difference in one earlier optimization example.

## Five binary melts

Tables 4–5 and S22–S23 distinguish changes between liquid functions from deviations relative to the phase diagrams. For LiF–KF, restoring entropy asymmetry changes the calculated equimolar liquidus by −11.18 K and the eutectic temperature by +0.34 K. The 101 records include 14 tabulated and 87 graphical readings. Some share an experimental source. The two descriptions of NaF–CsF coincide because the published entropy is zero.

[Four tests](../tests/test_binaries.py) verify the composition convention, the temperature derivatives on the liquidus and at the eutectic, and the equimolar limit in Eq. (S16). The limit test uses an explicitly constructed liquid with an equimolar eutectic. The [article check](../tools/check_article.py) reconstructs deviations and the RMS sensitivity from individual records and compares them with the printed tables. It also checks the 25 LiF–KF mixing enthalpies against their respective uncertainty or graphical intervals.

## LiCl–KCl

The thermodynamic calculations reproduce the central result. Liquids A and B have identical enthalpy curves and equal molar excess entropy and entropy curvature at 40 mol% LiCl. The partial molar excess entropy of KCl differs by 0.1562 J/(mol K), giving a 129.66 J/mol difference in chemical potential at 830 K. A remains liquid and B gives 0.667 mol% solid KCl. These are calculated examples for the omitted mixture. The measured liquidus of 826.15 ± 2 K places the feed above the liquidus.

| Comparison | Recalculation | Location |
|---|---|---|
| Five calorimetric transfers, thirteen mixtures | Driving force range narrows by 10.81–12.75% for L = 12 and 2.18–4.74% for L = 24 | Table 1a and Table S15 |
| Prescribed enthalpy curve | Attainable liquidus separation of 8.06 K, falling to 4.79 K when the molar excess entropy is fixed at the feed | Table 1b and Section S8 |
| Liquids A and B | Liquidus temperatures of 827.61 and 832.40 K, driving forces of −64.83 and +64.83 J/mol at 830 K | Figure 2 and Tables S17–S18 |
| All fourteen mixtures, L = 12, shared calorimetric transfers | Driving force between −170 and −48 J/mol at the same state | Table S14 |
| Seven withheld liquidus readings | RMS and maximum absolute deviations of 2.53 and 3.55 K for Eq. (8), 2.60 and 4.50 K for the two melting events and shared transfers | Tables S3, S8 and S13 |
| Historical comparison for the interval midpoint | RMS and maximum absolute deviations of 10.26 and 27.54 K for 21 digitized symbols | Table S8 |
| Melting at 59.5 mol% LiCl | Both A and B absorb 279.64 J/g at the first event. For A, complete melting requires 288.08 J/g after subtracting liquid sensible heat and 303.90 J/g with it included. | Table S19 |

## Thermodynamic comparisons in the revised discussion

[Figure 5](../paper/figure5.pdf) uses the same pure salt functions for all three liquids. Only A and B use the thirteen retained mixtures and five calorimetric transfers. The published [Sangster and Pelton assessment](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=13) uses its original coefficients. The last column gives the Gibbs energy of the equilibrium state minus that of the homogeneous liquid on a feed basis.

| Liquid at 40 mol% LiCl | Liquidus (K) | Initial driving force at 830 K (J/mol KCl) | Equilibrium solid (mol% of feed) | Gibbs energy change (J/mol of feed) |
|---|---:|---:|---:|---:|
| A | 827.61 | −64.83 | 0 | 0 |
| B | 832.40 | +64.83 | 0.667 | −0.21703 |
| Sangster and Pelton | 830.27 | +6.98 | 0.082 | −0.00287 |

For each curve the phase balance and the integrated driving force agree within 1e−8 J/mol of feed at the minimum and at 1.2 mol% solid. The initial driving force is a derivative. It cannot be substituted for the Gibbs energy change of the whole feed.

For the common partial molar excess enthalpy of KCl in A and B, saturation at 830 K requires a partial molar excess entropy of −0.2231 J/(mol K). A lies 0.0781 J/(mol K) above this value and B lies the same distance below. The equality of the offsets results from selecting the pair to maximize the smaller opposing driving force. The ratio of KCl activities in B and A is 1.01897 at both 830 and 900 K.

[The article check](../tools/check_article.py) integrates the stored derivatives of the reduced excess functions to obtain the enthalpy and entropy contributions to the thermodynamic factor at 900 K. They add 0.7472 and 0.2753 to the ideal value of one. At 900 K the two calculated liquids have equal thermodynamic factors of 2.022516 at the feed. Their KCl activities are 0.4770 and 0.4861. The composition variance in Section S8 is a consequence of equilibrium fluctuation theory for an exchange of neutral salts. It supplies no measurement of ionic charge fluctuations.

The revised paper cites 37 works in order of first use. The article checks also verify the numerical references to these sources in the SI. The molecular dynamics results and chlorine NMR observations are literature comparisons and supply no additional fitted parameters.

## Interpretation and corrections

- Compared both temperatures and the last crystal for each mixture with the table on page 1509 of [Basin et al.](https://xylenepower.com/LiClKClEutectic.pdf). The reported liquidus uncertainty is ±2 K. Using the same allowance for the earlier arrest is an assumption. The individual arrests and common eutectic now have different symbols.
- Distinguished the liquids in Figure S2 from A and B in Figure 2. Figure S2 uses Eq. (8), final melting alone and L = 24. Its liquidus temperatures at the omitted composition are 815.89 and 837.70 K. Of the three pairs in Table S18, only pair 3 represents A and B in the article.
- Checked the driving force against the KCl activity and the intercept of the tangent to the excess Gibbs energy. Checked the solid amount by the LiCl balance. The calculation concerns equilibrium and gives no nucleation or growth rate.
- Table 1a rounds width bounds outward. Table S15 gives values to the nearest 0.01 J/mol. All differences use unrounded numbers. Calculated examples establish attainable differences. Outer bounds enclose the permitted range and carry no probability interpretation.
- Added seven missing table captions and updated the references. Standardized signs, activities, reference displacements and labels for calorimetric treatments. The SI retains mathematical methods needed to reproduce the bounds.
- The current article has 44 pages and the SI has 61. The article notation on pp. 40–41 and Appendix A on pp. 57–61 share the same definitions. The [release check](REPRODUCTION.md) compares their text and layout after rebuilding. Both PDFs have bookmarked sections. Final LaTeX passes reported no unresolved references or overfull boxes. Compiling the LaTeX package in a fresh directory reproduced the text and layout of both PDFs as extracted by pdftotext.

## Follow-up to the notation audit of revision 1debe8f

The article and Appendix A distinguish the quantities below. These changes leave the model parameters, observations and calculated phase diagrams unchanged.

| Location | Interpretation | Numerical check |
|---|---|---|
| Eq. (1), Section S5 and Eq. (S15) | The pure salt driving force uses the pure crystal as reference. A solid solution requires both component activities. | The component correction of 41.53 J/mol KCl at 830 K follows from the illustrative solid activity of 0.9940. At interaction energies of 24.7 and 100 kJ/mol the higher-liquidus examples have 2.11 and 2.10 mol% mixed crystal. |
| Eq. (7) and Table S17 | The saturation composition can differ from the composition of the liquid present. | For A at 830 K the saturation condition gives 0.397289, while the liquid retains the feed composition of 0.400. For B the two compositions coincide at 0.402684. |
| Table 1b, Figure 4a and Table S18 | Table 1b holds the enthalpy curve of pair 3 fixed. Figure 4a bounds the absolute difference between mixing enthalpies from two descriptions at 58.2 mol% LiCl. | The attainable separations of 8.06 and 4.79 K in Table 1b refer to the same enthalpy curve. |
| Figure 5 and Section S8 | The feed energy is measured from the homogeneous liquid. The auxiliary liquid energy in the phase balance is relative to the unmixed pure crystals. | The abscissa in Figure 5a is in mol%. Multiplying the signed area to equilibrium by −0.01 gives −0.217034 J/mol of feed for B. |

### Reproducing the transfer correction

Section S5 uses 63.245 J/(mol K) for liquid LiCl when correcting the final temperatures of the five transfers. The temperature interpolation for the heating paths gives 63.2419754 J/(mol K) at 1070.51 K. In the sensitivity check the two liquid functions and reference shifts remain fixed. A change in this heat capacity changes the predicted minus measured transfer for mixture $j$ by $x_j (T_{\mathrm{end},j}-T_{\mathrm{end,LiCl}})\,\Delta C_{p,\mathrm{LiCl}}^\ell$. The pure LiCl transfer ends at 1070.57 K.

Using the [unrounded residuals](../results/transfer_residuals.csv), each original transfer has a margin of approximately 0.00008314 J/mol. Changing the constant to the interpolated value puts the first and third residuals outside their half-widths by 0.00003796 and 0.00032463 J/mol. The middle residual stays inside. This tests one pair at fixed parameters. It does not establish whether reoptimizing with that convention would preserve the same liquidus separation.

The [article checks](../tools/check_article.py) now verify the saturation and equilibrium liquid compositions for all four pairs in Table S17, both solid-solution balances, the component activity correction and the effect of the LiCl heat capacity on the transfer residuals.

## Reproducing the checks

Follow the [environment instructions](RELEASE.md). Run from the repository root with Poppler's pdftotext installed.

~~~sh
make integrity test verify
make revision paper
python tools/check_article.py
~~~

The history checks and 56 tests passed. A clean rerun reproduced all 53 files in the results directory byte for byte. The [article checks](../tools/check_article.py) evaluate selected identities and compare numerical table entries to the stored calculations. They also check caption order and selected shared results in both PDFs.

This review does not establish the physical validity of the assumed curvature limits, the uncertainty assigned to the early arrests or the calorimetric baseline. It does not authenticate every external reference. Section S6 records limitations of the historical plot and electrochemical data. The [author checklist](../paper/CHECKLIST.md) identifies outstanding publication details.
