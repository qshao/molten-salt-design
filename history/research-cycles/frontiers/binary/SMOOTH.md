# How rapidly must the liquid response change?

All Gibbs energies and liquid partial potentials in this note are in units of RT. x denotes the mole fraction of the first neutral salt A. At a reference U let f=gᴱ, k=f″, v=k′, L=ess sup |v| with k absolutely continuous. The ideal singularity is kept separately. Pure excess values are zero. These results impose bounds on changes in curvature, a stronger criterion than mere stability. Thermodynamics alone supplies no universal small upper bound L. All contact and temperature assumptions are explicit.

## One contact and one new point

At prescribed liquid composition c, the two partial excess potentials are

    ln γ_A = −∫ from c to 1 of (1−t) k(t) dt,
    ln γ_B = −∫ from 0 to c of t k(t) dt.

This follows from Gibbs–Duhem. The two triangularly weighted means of k are a=−2 ln γ_B/c² on the left and b=−2 ln γ_A/(1−c)² on the right. Write D(t)=t²/c² on the left, (1−t)²/(1−c)² on the right. Then b−a=∫ D v, ∫D=1/3. Thus L≥3|b−a|. Equality forces v to be constant almost everywhere with the prescribed sign, so **the unique smoothest completion in this norm is a cubic Margules function**. For zero difference the minimizer is a quadratic or zero. This result alone does not guarantee positive total curvature. [Controls and measured lower bounds](../results/binary/edge_L.csv)

For a trial solid with A fraction s and a liquid at x>c the difference in excess tangent height relative to c is ∫ from c to x of (s−t)k(t)dt. Write W=(x−c)(s−(x+c)/2). Eliminate k(c) using the right mean. The difference is W b + ∫ C v, with C zero left of c and

    C(t) = 1(t<x)(x−t)(s−(x+t)/2) − W D(t)   on t≥c.

To maximize either sign of the integral, put v=L(2p−1). Then 0≤p≤1 and ∫D p=[1/3+(b−a)/L]/2. Fill in order of decreasing signed C/D. This follows by transferring mass between any two positions in opposite order. On the middle interval the ratio is quadratic in (x−t)/(1−t). On the two outer intervals the ratio is constant. Solve the one-dimensional threshold and integrate the selected intervals exactly. Reflect the axes for x<c. These are sharp bounds on one linear functional when only the two means and L are imposed. They relax stability and all other observations. [Method](envelope.py) · [360 quadrature checks](../results/binary/envelope_checks.csv)

For last melting combine both separate terminal bounds into an outer rectangle and add ideal mixing. Thermal scenarios add the dimensionless excess chemical potential change of Study 38, the empirical enthalpy-only extrapolation, or independent changes bounded by 5000 |1/T−1/U|/R. The last uses hypothetical partial excess enthalpy magnitudes in J/mol. The heat scenario excludes two systems lacking the required basis. Evaluate the maximum precipitation drive with all crystal options at the low and high corners. At T_obs−10 require positive drive to be possible, at T_obs+10 require negative drive possible. Conversely the whole temperature interval is forced if even the lower drive is positive at the lower T and even the upper one negative at higher T, assuming a normal last crossing and existence. Test each observation separately, with no joint sufficiency. [Direct endpoint tests, numerical root intervals](../results/binary/bands.csv) and [summary](../results/binary/band_summary.csv). The classifications by endpoint signs and by outer numerical roots agree. Estimated widths assume ordinary single roots. Bounds truncated at 400 or 1550 K have only that search range as their meaning.

| L at supplied U, Study 38 thermal change | Contact compatible, of 271 | Median width K | Excluded among compatible | Forced within 10 K if feasible |
|---|---:|---:|---:|---:|
| Minimum per contact | 271 | 0 | 118 | 153 |
| 2 | 142 | 3.80 | 44 | 77 |
| 6 | 198 | 12.15 | 30 | 77 |
| 12 | 246 | 22.61 | 42 | 46 |
| 24 | 271 | 54.19 | 8 | 26 |
| Larger of both parent L | 218 | 11.79 | 39 | 81 |

At L=24 even independent ±5 kJ/mol leaves six exclusions. Wide intervals explain why reproducing one invariant often has little predictive value away from it.

## Simultaneous tests, with or without a known contact

For two pure terminal crystals assume a stable liquid at all tested compositions and temperatures, ordinary upper melting and decreasing drive of each relevant crystal during heating. When another feed richer in A must already be liquid at the lower temperature for this feed, A cannot drive solidification here. This follows from monotonicity of μ_A in x. Apply the mirror test for B. Include an exact contact when specified. If both possibilities are eliminated, record an order conflict. For a unique remaining crystal require nonnegative drive at the lower temperature. When both are possible the current numerical relaxation omits the lower inequality. Enforce all upper inequalities. For independent ±dx assay errors in the forecasts only, use the favorable composition extreme for each species separately. At the optional anchor both the temperature and the composition are exact. The same three thermal scenarios as above apply.

Represent each requirement as σᵢ μᵢᴱ(U)≤bᵢ. Substituting k=k(0)+∫v gives

    aᵢ k(0) + ∫ Kᵢ(t) v(t) dt ≤ bᵢ.

For A at x use a=−σ(1−x)²/2, K=−σ(1−max(x,t))²/2. For B use a=−σ x²/2, K=−σ max(x²−t²,0)/2. For any λ≥0 with Σ λᵢaᵢ=0 and positive denominator,

    L ≥ −Σ λᵢ bᵢ / ∫ |Σ λᵢ Kᵢ(t)| dt.                              (1)

This bound covers arbitrary functions in the stated smoothness class. A partitioned constant-v LP proposes multipliers. Its primal value is an upper bound for the *relaxed* minimum given feasibility and numerical tolerance, never a validation of a liquid. After balancing one coefficient, integrate the absolute quadratic exactly between each pair of nodes using its internal real roots. [shape.py](shape.py) · [Weights](../results/binary/smoothness_dual.csv) · [Full results](../results/binary/smoothness.csv). A [second implementation](check_shape.py) reconstructs the inequalities, uses three samples per interval to find the roots, then applies exact Simpson quadrature to each signed piece. The [531 values](../results/binary/smoothness_checked.csv) agree to 1.1×10⁻⁸ absolute. The 25 remaining scenarios are direct ordering contradictions. [100 random polynomial controls](../results/binary/smoothness_synthetic.csv) were all consistent. This is numerical verification, distinct from the interval proof for the molecular test.

Selected lower bounds with nominal feeds, Study 38 thermal change, ±10 K except the indicated measured widths. The U values are the compiled values. Free contact leaves U only as a temperature reference.

| Binary and set | No contact fixed | Exact contact | L of Study 38 / SP at U |
|---|---:|---:|---:|
| LiF–KF, 10 | 0.40 | 9.62 | 5.92 / 10.11 |
| NaF–CsF, 12 modern upper markers | 37.70 | 37.70 | 3.67 / 2.20 |
| NaF–CsF, 10 historical squares | 57.96 | 57.96 | 3.67 / 2.20 |
| NaF–CsF, 10 SP historical markers | 13.88 | 29.84 | 3.67 / 2.20 |
| NaCl–CsCl, 6 | 2.91 | 4.37 | 2.10 / 3.86 |
| LiCl–KCl, Basin, 14 | 2.44 | 3.91 | 3.81 / 4.01 |
| Same, ±2 K | 14.59 | Order conflict | 3.81 / 4.01 |
| NaF–RbF, 9 Holm | 0 | 3.68 | 1.82 / 7.19 |
| NaF–RbF, 9 Oak Ridge | 0.86 | 100.94 | 1.82 / 7.19 |
| NaF–RbF, 18 combined | 2.55 | 189.87 | 1.82 / 7.19 |

Parent values describe their own shapes. A comparison requires separately matching the thermal law, input and solids. For NaF–RbF, changing the exact contact to the ORNL one lowers 189.87 to 50.84. Under ±5 kJ/mol partial excess heat the analogous results are 75.97 and 21.50. At fixed Holm contact and independent ±.005 assay displacement in all 18 forecasts, the free-heat result drops from 75.97 to 27.99. The two lower bounds 189.87 and 2.55 refer to different relaxed problems. They do not establish a ratio of true material responses. The Basin order contradiction occurs at x(LiCl)=.58 where 630.15±2 K cannot equal exactly 627.15. Tiny composition shifts change the diagnosis. The [historical Coexistence check](../../cycle3/DING.md) independently identifies a conflict with marker 164.

## Two observed temperatures near a pure component

Use only the two NaF–CsF readings in [the molecular test](SOLUTE.md) with variables z,w,d,δ defined there. No information at the eutectic is needed. Set y=1−z, x=1−w. At B the two inequalities for a stable liquid imply

    b(y) ≤ 2(d+ln y)/(1−y)² = P,    b(x) ≥ 2(d+δ+ln x)/(1−x)² = Q.

Here b(u) is the right mean of k from u to 1. Couple the normalized weights by using sample t=u+(1−u)r with density 2(1−r) on 0≤r≤1. Their mean separation is 2(y−x)/3. Thus L≥3(Q−P)/[2(y−x)] when positive, with equality in the mean difference bound for affine k. The comparison holds over [x,1] only. It also implies some relative total curvature below d/(−ln y) from integrating k plus ideal curvature to the pure endpoint. [Implementation](terminal.py) · [All stresses](../results/binary/terminal.csv)

For ids 64 and 65, H≥20 kJ/mol implies L≥33.89 at B. The parents give 2.66 and 1.59. Allowing ±2 pixels each for marker and axes still gives 25.35, with ±.005 extra assay 19.57, then with ±2 K extra temperature 12.33 or with ±5 K extra 1.43. At the same assay and pixel stress with no extra temperature uncertainty, keeping L≤4 would require a mean H under 9.91 kJ/mol. The marked points are historical. The second replot and id 52's much higher sensitivity to pixels warn against interpreting this as measured liquid structure. The bound supplies a quantitative test for a new experiment.
