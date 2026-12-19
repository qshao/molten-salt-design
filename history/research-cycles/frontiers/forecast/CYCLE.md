# One calorimetric drop, a phase boundary and a necessary heat capacity

[Theory checks](cyclecheck.py) · [Numerical bounds](../results/forecast/closure.csv) · [Late external series](INL.md) · [LiF–KF control](KF.md) · [Source table](DROP.md)

## A test that allows different compositions

Suppose the fusion heat comes from a eutectic, the high-temperature enthalpy comes from a slightly different mixture, and the two liquids need not have the same heat capacity. Comparing the numbers as if they came from a single composition can be misleading. The following relation provides a necessary condition at **different** compositions. It uses neither a model for liquid activity nor pure liquid heat capacities. All quantities are molar in neutral formula-unit units at the same pressure, and all temperatures absolute.

Take e to be the liquid composition of a eutectic at T. Let a set of crystalline phases that coexist at T span a composition cell C containing e and b. Scale reaction amounts per mole of liquid formula units. Their unmixed enthalpies Hₛ(T,x) and entropies Sₛ(T,x) must be affine in x on this cell. One can take a simplex of independent phases with the actual solid compositions at the eutectic. A multiphase cell with ambiguous reaction amounts requires a specified simplex or an independently justified affine reference. Assume

- At e the liquid has the same Gibbs energy as the reference solids at T, a fusion enthalpy L relative to them, and remains the equilibrium liquid to U.
- At b a sample of known initial enthalpy has been brought to a homogeneous liquid at U. The liquid at b is stable throughout [A,U] with T < A < U. A may be an upper bound on final melting. No continuation of that liquid down to T is required.
- The equilibrium Gibbs value is convex in composition, concave in temperature, with phase separation allowed. The liquid paths can be integrated without an unresolved reaction or transition. Use one pressure and one reference throughout.

Write

    Qᵥ(x) = T [G_eq(v,x) − Hₛ(T,x) + v Sₛ(T,x)] / v.

At v ≥ T this is convex in x and nonpositive throughout C. The reference solids at T give admissible thermodynamic states. Equilibrium minimizes H−vS, and its value cannot exceed the same expression at those reference states. Equivalently the equilibrium Gibbs energy lies below its supporting tangent in temperature, using any coexisting assemblage. Q_T(e)=0. Put

    w = max { λ ∈ [0,1] | b = λe+(1−λ)y, y ∈ C },
    1/p = max { λ ∈ [0,1] | e = λb+(1−λ)y, y ∈ C }.

These are two linear programs. Require finite p. In a simplex the numbers are the smallest and largest ratios bᵢ/eᵢ in barycentric coordinates, omitting common zero entries. For pure crystals of KCl and LiCl, x is the LiCl mole fraction and for b≥e they are (1−b)/(1−e) and b/e respectively. Two applications of convexity give

    Q_A(b) ≤ w Q_A(e),     Q_U(b) ≥ p Q_U(e).                         (1)

The second sign follows by expressing e as a mixture containing b. Pure phases need not actually be stable at either measured temperature.

## Positive weights

Let D=H_l(U,b)−Hₛ(T,b), d=1−T/U, j=T(1/A−1/U), k=pd−w(d−j)>0. With heat capacities C_e and C_b on the two paths, integrate Gibbs–Helmholtz in opposite directions. For the eutectic,

    Q_v(e) = −(1−T/v)L − T ∫[T,v] C_e(s) (1/s−1/v) ds.

At the drop composition,

    Q_A(b)−Q_U(b) = jD − T ∫[A,U] C_b(s) (1/A−1/s) ds.

Subtract (1). The result is

    k L + ∫[T,U] W_e(s) C_e(s) ds + ∫[A,U] W_b(s) C_b(s) ds ≥ j D,     (2)
    W_e = T [p (1/s−1/U) − w max(1/s−1/A,0)],
    W_b = T (1/A−1/s)    for s≥A, zero below.

Both weights are nonnegative since p≥1≥w. Their sum need not be uniform. Let V be the integral of both weights. A reported upper L⁺ and lower D⁻ require weighted mean heat capacity at least (jD⁻−kL⁺)/V. A specified capacity ceiling gives a lower bound on L. A weighted mean constrains a path integral, not a particular temperature. At b=e the two inequalities are equalities and W_e+W_b=j everywhere. This gives the familiar enthalpy balance exactly.

The gap on the left minus right is the sum of two nonnegative Gibbs energy differences in (1). More stable competing phases away from the paths cannot evade the inequality. Improved bounds on the two remainder compositions can only strengthen it. When pure crystals coexist and a peritectic or a solid solution changes the reference composition cell, re-evaluate w, p, L and D. A metastable crystallization or a peak maximum assigned to A does not by itself provide an equilibrium bound. The theorem assumes molar normalizations for which both reaction enthalpies and phase fractions add linearly.

[400 constructed examples](../results/forecast/cyclecheck.csv) use 2–5 components and random solid simplices, zero crystalline heat capacities and quadratic composition dependence in the liquid with positive affine capacities. Checks compare the integrated gap with the two direct Gibbs gaps. Maximum absolute discrepancy 2.33×10⁻¹⁰ J/mol. The same-composition identity closes within 7.3×10⁻¹² J/mol. These are algebra tests. Synthetic values carry no experimental weight.

## Numerical test using LiCl–KCl

Use the [Basin report](https://xylenepower.com/LiClKClEutectic.pdf#page=1) as a scenario with e=.582 and T=625.15 K. The .601 feed is reported fully melted at 644.15 K with a 2 K width. With ordinary pure-crystal liquidus increasing from e on that side, b=.595 is liquid by A=646.15 K. The only use of that monotonicity is to license A. It is also possible to impose this upper temperature as an independent, testable hypothesis. The [2024 drop](https://doi.org/10.1063/5.0144910) from 297.73±.15 K to U=1070.51±.01 K gives 1216.56±2.71 J/g at b. The initial powder mixture is taken as separate pure crystals with negligible formation, strain, contamination and surface terms. The sample histories are in [DROP](DROP.md). Use 74.551 and 42.394 g/mol. At the other end, the [NIST compilation, Tables 27.13–14](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds61p2.pdf#page=243) recommends 3.13 kcal/mol for the eutectic with about 1% uncertainty. Adopt L⁺=13226.8792 J/mol conditionally. The recommended fusion is treated as per mole of **eutectic liquid**. Check phase identity and conversion from the actual sample composition in primary reports before making an experimental exclusion.

Use [JANAF solid LiCl](https://janaf.nist.gov/tables/Cl-043.html) and [KCl](https://janaf.nist.gov/tables/Cl-038.html) increments at 600 K of 15715 and 16270 J/mol relative to 298.15. Add 1 J/mol for tabulation and upper-bound sensible heat at 60 J/(mol K) between room and 298.15 and from 600 to 630 K. The latter ceilings are assumptions consistent with the neighboring tabulations. No bound on the accuracy of JANAF itself is claimed. With all these allowances D≥49.7846 kJ/mol nominally. Calculations use 53-digit interval arithmetic and outward rounding of input boxes in [closure.py](closure.py). Listed sufficient floors round down. Reading widths are scenarios. Additional loss subtracts from D before applying the test.

| e | b | T, K | A, K | Extra loss, J/mol | Required mean, J/(mol K) | Required above 852 K if lower band ≤74.916612 |
|---|---|---|---:|---:|---:|---:|
| .582 | .595 | 625.15 | 646.15 | 0 | 80.46 | 86.28 |
| .582 | .595 | 625.15 | 654.15 | 0 | 80.37 | 86.11 |
| .58–.59 | .595 | 623.15–628.15 | 646.15 | 0 | 79.64 | 84.69 |
| .58–.59 | .593–.597 | 623–630 | 654.15 | 0 | 78.91 | 83.22 |
| .575–.59 | .59–.60 | 620–630 | 654.15 | 0 | 77.17 | 79.67 |
| .575–.59 | .59–.60 | 620–630 | 654.15 | 500 | 76.10 | 77.40 |

Feed stresses retain the .601 phase-boundary feed at its stated composition or assume the same A holds. All cells enforce e≤b. At e=b the compressed bound may be loose because input intervals are rounded independently. The historical 17.3 cal/(mol K) at 625–852 K with ~3.5% uncertainty gives the upper scenario in the last column. Applying it to both paths and extending it to 620 K where needed are **extra assumptions**. At the nominal point and assuming that ceiling through 1070.51 K, fusion must exceed 15.657 kJ/mol. Conversely the absolute drop would need to move down at least 2.495 kJ/mol beyond the stated allowances to retain both that ceiling and L⁺. This addresses neither instrument covariance nor a change of crystalline phases. It is a check on a conjunction of claims.

The weighted mean depends on both paths. The [independent DSC readings](INL.md) cover less than a quarter of its weight. No independent high-temperature calorimetric series was verified here to close the rest. A heat capacity increase is one possible explanation. The pure drops in the same method differ from JANAF by several kJ/mol, a competing explanation that can be tested. The [fluoride control](KF.md) illustrates why systematic transfer errors deserve attention.

## A counterpart using excess heat capacity

For pure terminal crystals one can instead set Qᵥ(x)=T Gmix(v,x)/v for the homogeneous liquid. Let F₀ be the linear average of pure fusion Gibbs energies at e,T, F₁=(T/A)ΔG_fus,Li(A), and H₀ the linear average of pure fusion enthalpies at e,T. Assume b≥e. Now Q_T(e)=−F₀. At A, the derivative of the LiCl liquid partial potential with composition is nonnegative, and at b its value cannot exceed the pure crystal. Integrating d[Q_A(x)/(1−x)]/dx from e to b gives Q_A(b)≤w Q_A(e)−(1−w)F₁. At U the pure K endpoint and convexity give Q_U(b)≥p Q_U(e).

With j=T(1/A−1/U), k=p(1−T/U)−w(1−T/A) and the same nonnegative heat weights as before, replace total capacities by excess values and D by Hmix(b,U). The two inequalities give

    k L + ∫ [weight_e Cpᴱ(e) + weight_b Cpᴱ(b)] dv
       ≥ j Hmix(b,U) + (1−w) F₁ − (p−w) F₀ + k H₀.

At the nominal .582/.595, 625.15/646.15 K case use the aligned .595 drop minus its width and both shared pure transfers at their upper limits. Hmix(b,U)≥−5381.39 J/mol under that convention. For zero excess capacity this gives L≥13.563 kJ/mol. To permit L⁺, the weighted excess capacity must average at least .767 J/(mol K). Additional transfer error of about 346 J/mol erases this particular test. The [excess rows](../results/forecast/closure.csv) fix the common 1070.51 K alignment, in contrast with the raw total-capacity test above. These two routes depend on different reference information. Agreement is a useful diagnostic when pure transfers are known.
