# Carrying a binary constraint into higher mixtures

[Fixed design and subsequent choices](PLAN.md) · [Models](higher.py) · [Counts and input ids](../results/binary/mixtures/count.csv) · [Checks](check_higher.py)

The [binary analysis](README.md) motivates one conditional term. For a specified pair i,j, add to G/(RT) the contribution

    Aᵢⱼ xᵢ xⱼ (kᵢ+kⱼ)/(2D).

The pair rule uses D=kᵢu+kⱼ(1−u), u=(1+xᵢ−xⱼ)/2. The bath rule uses D=Σkₗxₗ. Here k denotes ionic stiffness. Every binary limit is exact and third species enter the second rule through the same elastic mean as in the coherent parent. A comes from the measured binary temperature and assumed assemblage alone. Both terms are entropic, vanishing on inactive boundaries. Isolated salts retain their original standards. Calculated derivatives of this scalar function include the denominator. A positive direction of the correction need not be the same for the partial chemical potentials of a third species.

Retain the five-choice core for the main tests. Allow one decision each for the basis, entropy continuation, denominator and edge selection, plus one independent temperature, giving ten. Each cation-centered diagnostic uses up to three supplied edges per four-component equation. Conservatively count 12 across the design. Count 14 with the nine-choice full Study 38 and one temperature. These two larger diagnostics are excluded from every selection. The total study explores multiple discrete options and development data already seen by both baseline families. [Earlier rationale](../../../mathematical-thermodynamics/overlap36/theory.md) · [Every observation](../results/binary/mixtures/temperatures.csv).

## Results on matched observations

Leave out all 13 contact inputs, even for the controls. In 378 records there are 14 published widths. Each of the entries below covers one. The original 391 ledger stays unchanged.

| Model | RMS | Equal-system RMS | Worst | >40 | Strict passes | Fully passing systems |
|---|---:|---:|---:|---:|---:|---:|
| Study 38 | 15.02 | 17.93 | 60.31 | 9 | 235 | 9 |
| SP | 18.43 | 29.21 | 97.94 | 20 | 247 | 8 |
| Core, bath, LiF–KF input | 17.94 | 28.38 | 104.59 | 14 | 219 | 7 |
| Core, pair, LiF–KF input | 17.93 | 28.40 | 105.03 | 14 | 219 | 7 |
| Study 38, bath, NaF–KF, diagnostic | 14.89 | 17.84 | 59.90 | 9 | 235 | 10 |
| Study 38, pair, NaCl–RbCl, diagnostic | 14.71 | 17.56 | 60.31 | 9 | 238 | 10 |

The lowest peak among eligible interventions belongs to the core with LiF–KF and the bath denominator. LiF–KF–RbF at id 523 remains at 104.59. In the 89 higher-component cases this model has 28.67 RMS and 25 passes versus Study 38's 20.33 and 41. The NaF–KF diagnostic actually improves the sodium ternary worst by 4.79 K, but shifts the bottleneck to NaF–KF–RbF. Four points lose strict status, four gain it on the full panel. The original 391 including input events give 15.04 / 59.90 RMS and peak on that diagnostic versus 15.16 / 60.31 for Study 38. The 391 accounting uses the original reported compositions even when the predicted invariant composition differs. It cannot count reproducing an input as an independent forecast. [Full](../results/binary/mixtures/scores.csv) · [378 and 89](../results/binary/mixtures/other.csv)

The guard requires a smaller peak, no worse balanced RMS, no loss of a completely passing system and no new severe miss in the training subset. It keeps Study 38 in every withheld system, source, compilation, cation and halide fold, whether or not the binary inputs from the withheld group are allowed. A missing input reverts the corresponding intervention to the unmodified core. Raw selection and forced intervention remain in the [fold reports](../results/binary/mixtures/held.csv). Holding out labels does not erase historical overlap in parent design.

The separate [29-row numerical diagnostic](../results/binary/mixtures/numerical.csv) includes five extra readings. The core with the LiF–CsF bath term gives a smaller peak of 39.14 and pooled RMS 18.29, with only 13 passes and 1/11 inside widths. The unmodified core gives 41.29, 18.23 and 14 passes. Study 38 gives 53.37, 19.37, 16 passes, 2/11 inside. The supplemental assignment and difficult D18 reading are documented in the [prior work](../../cycle1/FINDINGS.md). A better maximum on this panel fails the overall criterion.

[Physical checks](../results/binary/mixtures/checks.csv) cover 222 combinations of a multicomponent chemistry and a model with an active intervention. The largest near-face partial error was 2.36×10⁻⁶ J/mol at 10⁻¹⁰ spectators. Finite differences checked gradients, Hessians, H and Cp and reversed ordering was tested. All 65 models including controls gave bracketed roots. The [eight section checks](../results/binary/mixtures/shape_counts.csv) cover eight selected models. The eligible core–LiF–KF bath gives 41/45 resolved slopes right versus Study 38's 43. The NaF–KF full-parent diagnostic has an additional within-phase turn. Both give 2/3 resolved bends. The [CsF vapor pressure diagnostic](../results/binary/mixtures/vapor.csv) with the piecewise standard gives 1.230 and .722 Pa respectively, versus Study 38's .725 and a target of .520±.018 Pa. These are numerical diagnostics, without a proof of homogeneous stability throughout the simplex. None warrants a replacement.
