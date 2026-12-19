# Reconstruct an invariant without entering its temperature, composition or primary labels

[Data and rational verifier](certify_basin.py) · [Search](basinproof.py) · [Signed margins](../results/forecast/basin_checked.csv) · [Interior example](../results/forecast/basin_interior.csv) · [Heat extension](JOINT.md)

## Exact question

[Basin et al., Table on p. 1509](https://xylenepower.com/LiClKClEutectic.pdf#page=1) give 14 interior final-melting temperatures for LiCl–KCl from oscillation phase analysis and thermal analysis, with a stated ±2 K accuracy. Use the printed feeds, no adjustment, x the LiCl mole fraction. Retain both close neighbors at 45 and 45.1 mol% KCl. The experiment used 5 K/min. The reported eutectic, the 14 first-melting readings and the two primary columns are kept aside. This is a deterministic reanalysis. The study has been read before.

The two pure melting temperatures at 607 and 774 °C differ from the fixed project melting temperatures by +2.850 and −3.168 K (model minus observation). **All 16 readings at their stated widths are impossible with the fixed anchors.** The question below concerns the 14 interior readings. Any common temperature adjustment would require a new proof.

Take a single homogeneous stable liquid, pure endmember solids, a simple eutectic and ordinary melting on both sides, 600–1100 K. Use the fixed [SP](https://srd.nist.gov/jpcrdreprint/1.555803.pdf) Eq. 44 mixing heat H=(−17570−377x)x(1−x) J/mol as a temperature-independent hypothesis across the range. The measurements underlying the expression were near 1013 K. We test that extension separately. Define

    Gmix/(RT) = x ln x + (1−x) ln(1−x) + H/(RT) + f(x),
    f(0)=f(1)=0,     f=−Sᴱ/R,     k=f″,     Lip(k)≤L.

L is dimensionless for x on [0,1]. It controls variation of the excess entropy curvature. No bound on its constant part has been imposed. The two solid drives are

    D_s = ΔG_fus,s/(RT) + ln x_s + [H+(s−x)H′]/(RT) + A_s(x),
    A_s(x)=f+(s−x)f′,   s=0 for KCl, 1 for LiCl.

Pure coefficients (J/mol, K) for ΔG=a+T(b+cT+e ln T)+F/T are in the verifier. Positive D means the solid can lower G. Both drives decrease with T because ΔH_fus,s+H̄_s stays positive. The respective pure minima are 20926 and 17683 J/mol, and the partial mixing heat minima are −17947 and −17570. At fixed T, D′_s=(s−x)Gmix″/(RT). Thus one drive decreases in x and the other increases. Strict stability and ordinary melting make a single crossing, with one arm falling and the other rising.

## Lower bound and example

Sort the feeds by x and try n K-rich primary assignments followed by the remaining Li-rich assignments. Monotone ordering within ±2 leaves only n=7,8,9. Require both D_s≤0 at the hot limit and the assigned D_s≥0 at the cold limit. These are necessary for the assigned phase to win. The tests alone do not force it to win if the other root is also in the interval. The positive construction checks the actual maximum.

For v=k′ bounded almost everywhere,

    A_s = −(x−s)² k(0)/2 + ∫₀¹ K_s(x,t) v(t) dt,
    K_0 = min(0,t²−x²)/2,        K_1 = −(1−max(x,t))²/2.

Orient constraints as c_i+A_i≤0, absorbing signs into A_i. Choose nonnegative weights annihilating the k(0) column. A necessary inequality follows immediately,

    Σ λ_i c_i ≤ L ∫ |Σ λ_i K_i|.

The [moment solver](MOMENTS.md) suggests the weights. The verifier treats decimal coefficients as rationals, repairs the cancellation exactly with one positive multiplier, and checks signs independently of the solver. For each quadratic between nodes evaluate the Bernstein coefficients. Their mean absolute value times the width bounds the absolute integral from above. Subdivide where their signs differ. Pure functions and logarithms use 53-digit interval arithmetic. Test a target sign by including the opposite weak inequality and obtaining a positive contradiction.

| n | Verified necessary L above | Consequence at L≤24 |
|---:|---:|---|
| 7 | 78.12 | Excluded |
| 8 | 15.7528 | Feasible |
| 9 | 203.50 | Excluded |

A piecewise linear k with L below 15.753 gives strict margins at all 14 interior readings. The verifier integrates it in rationals, verifies k>−4 and H″ is positive by the formula above. Since ideal curvature is at least 4, the total liquid is strictly stable at every composition. The example gives RMS 1.735 K, maximum 1.999990 K, x_E=.580844 and T_E=627.278 K. It certifies existence. Its many auxiliary intervals are outside the compact predictive model budget. All readings entered the test.

## What is forced at L≤24?

This is an explicit smoothness scenario, not an experimental uncertainty law. Excluding n=7 and 9 leaves the assignments printed by Basin et al. Use four probes in the remaining class.

| x | T, K | K drive | Li drive | Implication |
|---:|---:|---|---|---|
| .58209 | 625.39 | positive | positive | At least one solid favored everywhere |
| .58146 | 628.24 | negative | negative | Some liquid already stable |
| .58054 | 627.43 | positive | negative | K primary |
| .58308 | 626.36 | negative | positive | Li primary |

Consequently **.58054 < x_E < .58308 and 625.39 < T_E < 628.24 K**. The reported .582 is inside. The 625.15 K central reading is 0.24 K below the lower edge. Individual first-melting values span 623.15–626.15 K. The ±2 for final melting does not define an exact joint probability distribution for the first-melting events. The [later DSC onset](INL.md) gives a separate check.

## Terminal solid substitution

Basin et al. discuss solid solubility. See also the [Aachen comparison](https://publications.rwth-aachen.de/record/989675/files/989675.pdf#page=109) and [Argonne report](https://publications.anl.gov/anlpubs/2023/10/184722.pdf#page=12). As numerical stresses, use symmetric regular solid coefficients 24.7 and 100 kJ/mol following the project readings of [Yingling et al.](https://doi.org/10.1016/j.jct.2022.106974) and [Lu et al.](https://doi.org/10.1360/TB-2019-0416). Only that solid interaction is borrowed. The liquid, pure standards and uncertainty protocol stay the same.

With y the fraction of the minority salt in a terminal solid, add to its major-species drive the maximum over y of

    y d − y ln y − (1−y) ln(1−y) − W y(1−y)/(RT),

where d is the minor minus major drive. This maximum is convex in d. At the upper temperature impose tangent cuts for both branches. The winning branch at the unknown melting temperature has d≤0, so its minority fraction cannot exceed the zero-field binodal at the hot bound. In moving down to the lower temperature B the field increases by at most 28000(1/B−1/U)/R with U the hot bound. Each observed-feed transfer heat exceeds 5687 J/mol to rounding down over ±10 K, while W y(1−y) for these winning compositions stays below 1802 J/mol. Hence the same solid can supply the lower inequality. Bound its convex maximum from above by chords over successively tightened d intervals. This is a [numerical relaxation](regular.py) conditional on the ordered split. Near-solver tolerances prevent a certified lower bound.

| W, kJ/mol | Relaxed L at n=8 | Constructed L | Example x_E | T_E, K | Interior RMS / max, K |
|---:|---:|---:|---:|---:|---:|
| 24.7 | 15.825 | 15.9881 | .58077 | 627.16 | 1.84 / 2.00 |
| 100 | 15.753 | 15.9186 | .58077 | 627.17 | 1.85 / 2.00 |

The [constructed cases](positive.py) solve the competing solid minimum directly and sample liquid curvature, transfer heat, direction and solid compositions in [the curves](../results/forecast/regular_curves.csv). Both have maxima below 2 K before rounding. The close temperatures show insensitivity of these examples. They do not prove that all admissible regular-solid predictions cluster in the pure-terminal interval.
