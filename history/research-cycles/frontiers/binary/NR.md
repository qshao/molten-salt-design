# NaF–RbF, source transfer and missing information

A positive result on the original 9 markers prompted this follow-up. At the compiled 940.15 K input, [all 15 pair formulas](../results/binary/link_edges.csv) keep all nine errors below 10 K. The markers and invariant both originate from Holm. The project SP assessment used these data too. Structural decisions followed inspection of these systems. These are cross-source sensitivity tests with no untouched instrument record.

## Sources and handling

[Holm 1965](https://doi.org/10.3891/acta.chem.scand.19-0638) was not recovered for direct table verification. Use the [Sangster–Pelton replot Fig. 6](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=10), nine existing upper symbols ids 441–449 and invariant 507. The review favors Holm's 667 °C at .328 NaF and summarizes the other values 675 and 644 °C. [ORNL-2548 p. 19](https://moltensalt.org/references/static/downloads/pdf/ORNL-2548.pdf#page=25) gives the preliminary .27 NaF value, 675±10 °C. [Yin et al.](https://doi.org/10.1016/j.jfluchem.2018.09.008) provide another assessment, used for context only. The Oak Ridge program is also the source of a disputed ternary minimum. [Provenance](../../cycle2/ARCHIVE.md). The early .33 NaF, 644 °C is only an alternative sensitivity.

[Transcribed Fig. 3.6](nr_symbols.csv) · [Axes and protocol](PLAN.md) · [Readings and perturbations](../results/binary/nr_readings.csv). PDF SHA256 90d2e4ef1042c15c204bf28d23f30d6d437fda6e5fa868469aced2ff5c0436f6. Use Poppler at 204 dpi, page 25, crop x=365, y=696, width 1210, height 907. The primary challenge uses nine assumed upper events, four open and five filled, with two pure points, the near-invariant point, the invariant, two additional ambiguous markers and all lower symbols left in the file. These upper assignments come from position in the plot. Unknown amounts of series overlap, resolution or event ambiguity remain. The different styles need not denote independent experiments. Test sensitivity to the other assignments before relying on an apparent pass. The two optimistic errors in nr_scores.csv allow independent endpoint and marker moves on this added diagram, keeping Holm fixed. They do not constitute measurement widths or a proof of simultaneous attainability.

## Calculations

Use the same two pure solids and fusion standards throughout. Eutectic temperature only, composition predicted independently. H is the energy version, C uses the constant enthalpy approximation. See [equations](README.md). Temperatures below are in K.

| Liquid | Input | Holm RMS / worst | Holm <10 | Oak Ridge RMS / worst | Oak Ridge <10 |
|---|---|---:|---:|---:|---:|
| Study 38 | Fixed | 8.54 / 14.94 | 7 | 19.59 / 39.37 | 4 |
| Project SP | Fixed | 4.54 / 10.49 | 8 | 15.99 / 35.85 | 5 |
| Pair d=1 H | Holm | 4.33 / 7.37 | 9 | 13.90 / 27.13 | 4 |
| Pair d=1 H | Oak Ridge | 4.96 / 7.99 | 9 | 9.07 / 14.58 | 6 |
| Pair d=1 C | Oak Ridge | 6.00 / 10.29 | 8 | 8.15 / 13.60 | 6 |
| mol_rad_S | Holm | 6.39 / 9.70 | 9 | 17.19 / 33.33 | 4 |
| mol_rad_S | Oak Ridge | 3.37 / 5.50 | 9 | 12.78 / 21.52 | 4 |

The d=1 H law conditioned on Oak Ridge achieves 15/18 at 7.31 RMS and 14.58 worst. With the near-invariant marker included the worst increases to 19.90 and with both additional readings to 48.33. The d=1 law predicts .3063 NaF at the Oak Ridge contact, differing from .27, and .3148 for Holm versus .328. The corresponding stiffness entropy figures are .3161 and .3235. The favorable Holm score of mol_rad_S from Oak Ridge does not carry through its documented input uncertainty. At 948.15−10 K the Holm peak is 12.24 and at 948.15+10 it is 13.46. Conversely the original Oak Ridge markers often disagree with formulations selected on Holm. The [shape bound](SMOOTH.md) shows the danger of imposing both T and x as exact.

The high-temperature calorimetric representation from [Sangster–Pelton, Eq. 34](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=10) is 375 x(1−x) J/mol at 1008 °C. At equimolar and 1281.15 K this gives 93.75 J/mol. The d=1 H transfer from Oak Ridge gives 762.93, from Holm 546.27, while mol_rad_S and Study 38 both give 285.31. The C comparison enforces the representation as input. These checks do not assume a uniform heat extrapolation to 940 K except where explicitly indicated. [Pair errors](../results/binary/nr_scores.csv) · [Heat continuation](../results/binary/nr_heat_scores.csv) · [Projection sensitivity](../results/binary/input_stress_scores.csv)
