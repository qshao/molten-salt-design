# Combining phase and calorimetric information

[Search](coupled.py) · [Construction](jointproof.py) · [Independent check](certify_joint.py) · [Results](../results/forecast/joint_checked.csv) · [Thermal law](heatlaw.py) · [Reference sensitivity](DROP.md)

## What if the three mixing heats are accurate?

Repeat the [14-interior analysis](BASIN.md) with two unknown fields. Use all three 2024 derived mixing heats at their printed widths, exact feed numbers as normalized in [DROP](DROP.md), and a common temperature interpretation. Keep pure terminal solids, ordinary melting, strict liquid stability and a simple eutectic. Set Cpᴱ=0. Thus

    Gmix/(RT) = ideal + (1000/T) h(x) + g(x),
    h=Hmix/(1000 R),       g=−Sᴱ/R.

Set both fields to zero at pure endpoints. Use the maximum of the two second-derivative Lipschitz constants as L. The 1000 K scale makes the two fields comparable around the high-temperature experiments. It is a modeling choice. For fixed T both partial contributions and the heat H itself are linear observations. The same [moment representation](MOMENTS.md) works for both.

A dual proof must eliminate both free constant curvatures. Correct one drive multiplier and then one heat multiplier as rationals, and check positivity after both corrections. Sum the two absolute kernel integrals as the dual cost. [The verifier](certify_joint.py) does this without a cone or LP solver.

| K-rich count in increasing x | Verified L above | Strict example below |
|---:|---:|---:|
| 7 | 29.57 | — |
| 8 | 10.67714 | 10.6773 |
| 9 | 64.39 | — |

The upper example has h″>0 and g″>−4 everywhere. It passes the partial heat tests at infinite dilution, hence also at all other feeds because the partial heating contributions are monotone. Its interior RMS and worst errors are 1.754 and 1.999988 K. Its three mixing heats are −2700.0001, −3669.9999 and −2990.0001 J/mol, each within roughly **0.0001 J/mol of one edge of the allowed interval**. This is a diagnostic existence example, with very little slack. Its many knots preclude its use as a compact predictive correlation.

At L≤12 the four probes at (.58218,625.30), (.5822,628.92), (.5805,627.44) and (.5839,627.05), in the same sign order as [the fixed heat check](BASIN.md), give

    .5805 < x_E < .5839,      625.30 K < T_E < 628.92 K.

The example has .581582 and 628.013 K. The verified heat and slope at .582 are between −3.6968 and −3.6661 kJ/mol, and 1.579 and 1.866 kJ/mol per unit mole fraction. The .595 heat bounds a nonnegative weighted average of H″ by 2·3.670/(.595·.405). Its oscillation is at most 12R in kJ/mol, hence |H″|<131. Taylor's bound over .0019 gives <.0038 kJ/mol of heat movement. Adding the pure fusion terms over the entire rectangle of x_E and T_E gives **15.68562–15.78456 kJ/mol** for the equilibrium fusion heat of one mole of eutectic liquid relative to the assumed pure crystals.

## An independent conflict and its scope

The [NIST compilation, Tables 27.13 and 27.14](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds61p2.pdf#page=243) gives 3.13 kcal/mol at 58.5 mol% LiCl and 355 °C, about 13.10 kJ/mol with an indicated uncertainty of order 1%. Its upper scenario 13.227 is well below the preceding conditional range. The [Aachen thesis, Table 6-6](https://publications.rwth-aachen.de/record/989675/files/989675.pdf#page=110) compiles measurements near 41–42 mol% KCl including [Clark](https://doi.org/10.1021/je60056a023) at 12.97±.08, Powers at 14.88±2, Aukrust at 13.8±.84, Solomons at 13.39±.25, Korin and Soifer at 12.12±.6, and Markov at 12.34 kJ/mol. Their methods, uncertainties and sample compositions differ. The wider entries can overlap the conditional calculation. They must not be counted as independent replicates of a single known thermodynamic state.

For a sample at x near but different from e=x_E, the first isothermal melting fraction is min(x/e,(1−x)/(1−e)) for two pure crystals. Its isothermal heat per mole of feed is that fraction times the per-liquid heat. A total integrated peak can also include progressive melting and sensible heat. This distinction, the reference offsets in [DROP](DROP.md) and the assumed thermal law all need checking before attributing the discrepancy to physical interactions.

## Let the heat vary without breaking Gibbs–Helmholtz

At U=1070.51 K use the same two fields and add to G the term

    4x(1−x) [∫_U^T c(v) dv − T ∫_U^T c(v) dv/v].

This gives exactly Cpᴱ=4x(1−x)c(T). Test a constant c or two levels with a change at 852 K. The second is an integral sensitivity, with continuous G and S. A discontinuity in Cp has no established microscopic basis here. The [numerical table](../results/forecast/heatlaw.csv) uses the same phase inequalities, n=8 here, ±2 K and L≤12. Values are enthalpy differences at a **fixed evaluation point** x=.582, T=626.5 K, in kJ/mol. They need not be attainable at the actual invariant or with a globally stable liquid. These outer ranges were computed numerically.

| 2024 constraint | c=0 | c=4 | c=6 J/(mol K) |
|---|---:|---:|---:|
| None | 11.95–19.08 | 12.23–19.06 | 12.37–19.05 |
| Reported heats | 15.71–15.74 | 13.98–14.05 | 13.12–13.21 |
| Shared pure errors | 15.49–17.75 | 13.52–16.02 | 12.60–15.16 |
| Only affine-free contrast | 15.49–18.77 | 13.52–17.03 | 12.60–16.13 |

A positive low-temperature excess Cp can reduce the fusion discrepancy. It worsens the [later DSC comparison](INL.md) on 698–803 K. The [one-drop bound](CYCLE.md) addresses the actual heat-capacity requirement with fewer assumptions. A separate [stability-only search](stable.py) using convexity at two temperatures supplied candidate inequalities. In [960 rows](../results/forecast/stable.csv) the first solve included 244 insufficient-progress statuses. No conclusion rests on these failing solves or an optimizer infeasibility label.
