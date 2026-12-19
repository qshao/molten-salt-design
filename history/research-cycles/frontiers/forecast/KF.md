# Matched-composition fluoride control

[Equimolar calculation](kf.py) · [Pure and mixed comparison](kf_reference.py) · [Results](../results/forecast/kf_models.csv) · [Raw drops](../../../mathematical-thermodynamics/overlap36/inputs/beilmann.csv)

The equal-composition limit of the [cycle](CYCLE.md) is a useful reference check. Equimolar LiF–KF has an older enthalpy relation and separate drop measurements. In the absence of initial mixing, alternate solid phases or incomplete fusion, the drop from room temperature to U is the sum of solid heating, isothermal fusion and liquid heating. For an off-eutectic sample, the latter two refer to an enthalpy difference between pure solids and the liquid continuation at one chosen temperature, plus the liquid path. Equating this to a measured isothermal latent heat needs a true eutectic.

[ORNL-2150, p. 94, mixture 102](https://info.ornl.gov/sites/publications/Files/Pub174488.pdf#page=106) gives 93 cal/g, 42.1 g/mol, 492 °C. Use the original liquid relation −23.8+.5839t−.0001028t² cal/g with t in °C. Its derivative depends on the temperature origin. The alternative Kelvin calculation is only a stress in the [shift table](../results/forecast/kf_shifts.csv), given an ambiguous [later reproduction](https://inldigitallibrary.inl.gov/content/uploads/50/2026/04/Sort_7123.pdf#page=110). The historical table does not establish an individual fusion uncertainty here. Its general heat-capacity allowance cannot be assigned to fusion.

At x=.5 and 765.15 K the historical fusion heat converts to 16.382 kJ/mol. Study 38 gives 17.527 and SP gives 20.709. At their own simple eutectics their respective predictions are (.5163, 763.23 K, 17.48 kJ/mol) and (.5103, 764.98 K, 20.70 kJ/mol). Study 38 is closer on the heat, SP on T. The two answers should be judged together. The table's polynomial solid enthalpy at 765.15 K exceeds the [JANAF LiF](https://janaf.nist.gov/tables/F-023.html) and [KF](https://janaf.nist.gov/tables/F-019.html) crystal increment estimate by 1.63 kJ/mol. The latter is 24.003 kJ/mol by cubic Hermite interpolation between 700 and 800 K. Use 24.080 as a sensitivity.

## A large absolute difference can coexist with good increments

The [Beilmann thesis, Table 3.3 and methods](https://archiv.ub.uni-heidelberg.de/volltextserver/15187/1/Thermodynamic%20investigation%20of%20fluoride%20salts%20for%20nuclear%20energy%20production.pdf#page=57) reports drop means, standard deviations and counts relative to 298 K. Mixtures were premelted, cooled and ground. The initial states may have a different energy from pure solid powders. Treat one standard deviation as a sensitivity interval. The nine equimolar drops span 884.5–1083.2 K. Keep the historical fusion value and JANAF solid increment fixed in each row, varying only liquid heating.

| Liquid heating | Absolute RMS, kJ/mol | Worst, kJ/mol | Common shift allowing all readings, kJ/mol | Smallest scatter multiplier after a shift |
|---|---:|---:|---:|---:|
| ORNL | 6.47 | 8.18 | 4.67–6.88 | .574 |
| Study 38 | 7.23 | 9.03 | 5.34–7.48 | .576 |
| SP | 9.22 | 11.43 | 6.74–8.65 | .621 |

The shift intervals are intersections of residual ± scatter. Each limiting multiplier is the largest absolute residual difference divided by the sum of the corresponding scatters. Every pairwise test passes at unit widths. Thus the change with temperature has much less discriminatory power than the absolute discrepancy suggests. Changing the latent to the respective parent prediction subtracts its latent excess from the necessary shift. This does not close either gap.

**Pure control.** In [the wider table](../results/forecast/kf_absolute_summary.csv) compare every drop to a weighted JANAF liquid transfer plus the predicted excess enthalpy. Pure KF alone averages +7.587 kJ/mol and reaches +11.918. Allow independent constant offsets on the two component references. The best worst normalized error on pure KF alone is 1.119, the same attained by Study 38, SP and zero mixing on the entire series. Offsets are a diagnostic of identifiability. They were never added to the thermodynamic models.

**Remove an affine reference.** At nearby temperatures combine the pure KF, .25 and .75 measurements with weights 8(−2/3, 1, −1/3) after aligning to .25 with 70 J/(mol K). The factor 8 returns W for H=W x(1−x). Include a separate ±40 J/(mol K) alignment stress. The [eight contrasts](../results/forecast/kf_contrast.csv) have large pointwise scatter. Assuming independent repetitions and a single constant contrast over roughly 172 K gives −20.03 ±5.09 kJ/mol from scatter divided by √n. That stronger assumption still gives little basis for choosing the liquid law. The independent Rb series involves different compositions and a peritectic. Assigning the 55 cal/g entry to an equimolar invariant there would require additional evidence.
