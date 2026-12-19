# Independent onset and heat capacity at near-eutectic LiCl–KCl

[Calculation](inl.py) · [Points](../results/forecast/inl_points.csv) · [Scores](../results/forecast/inl_scores.csv) · [Onset](../results/forecast/inl_onset.csv) · [Integral](../results/forecast/inl_cycle.csv)

The [DOE manuscript of Malakkal et al., Tables II and IV](https://www.osti.gov/servlets/purl/3014398#page=12) was retrieved after the two [Basin](BASIN.md) and [joint](JOINT.md) constructions. [Article DOI](https://doi.org/10.1016/j.commatsci.2025.114349). The accepted manuscript used here is INL/JOU-25-86493-Revision-0, SHA256 ec43f9f175875db4577441f6e369d6ffe20fbe6bca4689e3cdb56a87a8353645. No digitization or temperature regression. No recalibration to the new data.

## Fusion onset

The paper describes a tangent onset during repeated DSC ramps (10 °C/min), 353.9 ± .45 °C or 627.05 K. The methods specify 59.3 and 41.7 mol%, a sum of 101%. The results name 59.3% LiCl. Retain ambiguity about the exact feed. At an equilibrium simple eutectic with the two primary crystals present, first melting is invariant to a small error in the overall composition. Peak or completion temperature would have a different interpretation.

| Model | Predicted x at invariant | T, K | Prediction minus onset, K |
|---|---:|---:|---:|
| Study 38 | .58537 | 623.319 | −3.731 |
| SP | .59492 | 627.806 | +.756 |
| Eq. 44 enthalpy with ideal mixing entropy only | .57275 | 598.770 | −28.280 |
| Eq. 44 plus constrained excess entropy example | .58084 | 627.278 | +.228 |
| Balanced two-field example | .58158 | 628.013 | +.963 |

The observed central value lies in both previously derived intervals, 625.39–628.24 K and 625.30–628.92 K. These are compatibility intervals conditional on the thermal law, smoothness, pure standards and the 14 earlier liquidus widths. No guarantee of independent calibration follows. Only the entropy example is within the printed ±.45. One later first-melting observation cannot validate the reconstructed liquidus across the system. It is kept separate from the pooled final-melting score.

## Independent check on the temperature dependence

Use all eight measured liquid capacities from 425 to 530 °C with x=.593. Add the excess prediction to a common [LiCl](https://janaf.nist.gov/tables/Cl-042.html) and [KCl](https://janaf.nist.gov/tables/Cl-037.html) pure liquid interpolation, 67.693−.00946(T−600) and 73.597 J/(mol K). The authors distinguish repeat scatter from an estimated 5–15% overall uncertainty. These are scenarios, with no probability weights assigned.

| Model | RMS | Worst | Within repeat scatter | Within 5% | Within 15% |
|---|---:|---:|---:|---:|---:|
| SP, zero excess Cp here | 6.64 | 7.48 | 0/8 | 0/8 | 8/8 |
| Study 38 | 9.85 | 10.26 | 0/8 | 0/8 | 1/8 |
| Test Cpᴱ=24x(1−x) | 12.40 | 13.27 | 0/8 | 0/8 | 0/8 |

All errors in J/(mol K). At .583 or .593/1.01 the ranking persists. A single multiplicative calibration plus pointwise repeat scatter cannot explain the shape even for SP. The minimum necessary upward adjustment is 11.75% at one temperature while another permits at most 7.41%. For Study 38 the corresponding values are 16.33 and 13.43%. A temperature-dependent systematic error remains possible. Adding positive excess heat capacity over the measured range moves both models in the wrong direction.

## Consequences for the [calorimetric cycle](CYCLE.md)

At the nominal scenarios e=.582, b=.595, T=625.15, A=646.15 and U=1070.51 K the eight-point interval covers 23.68% of the positive heat-capacity weight, 15.57% through the eutectic path and 8.11% through the drop composition. Assume linear interpolation only between the measured temperatures and apply to both compositions. The weighted central mean is 62.60. Using the nominal 80.46 necessary mean, everything outside this short interval must average ≥86.00. A generous ceiling of 115% of the data plus a repeat scatter reduces that requirement to 82.88. If the remaining region below 852 K is also bounded by 74.916612, the region above 852 K needs ≥87.37 J/(mol K). This inference depends on all of the reference assumptions and ceilings.

The common pure approximation plus SP and Study 38 give full weighted predictions of 68.74 and 71.28, respectively. The discrepancy motivates an absolute high-temperature transfer check and verification of the original eutectic fusion and composition before changing the thermal law. None of these extrapolations was observed by the DOE study.
