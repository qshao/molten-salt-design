# Testing an ideal mixture of associates without fitting their energies

We consider a common anion and neutral salt formula units. A group of size n occupies n cation positions with their neutralizing anions. It is a statistical unit in the equation of state. Its size is not a measured coordination number or a geometrical diameter. The equal-size ideal mixture is related to the [modified associate formalism, Saulov, Vladimirov and Klimenko, Eqs. 44–53](https://arxiv.org/pdf/1301.3213#page=7). This test admits arbitrary size-n species counts, degeneracies and internal energies. It excludes interactions *between* groups. Free energies depend on temperature, but at any fixed temperature must be the same at both feeds. It tests the full liquid. A projected cluster correction added to a different parent, such as the [cycle 12 ring](../../cycle12/REVIEW.md), is outside this class.

## Composition and field

Let N count each salt in a group, |N|=n, p be the dimensionless partial *mixing* potentials, and a_N≥0 an unspecified internal partition weight including all states of that count. Normalize pure standards so that a_{n eᵢ}=1. Equilibrium of ideal group mixing gives probabilities

    P_N = a_N exp(N·p),   ΣP_N=1,   Σ N P_N = n x.

This follows either by minimization over group populations at fixed salt amounts or by differentiating the Legendre transform of log Σ a_N exp(N·η) divided by n and choosing the zero-log-partition gauge. The scalar free energy is x·p. Invert the covariance of N divided by n on independent coordinates for the tangent Hessian. No additive ideal correction is used.

With prescribed p at x, the three pure masses are exp(n pᵢ). For each binary face omitting i let

    fᵢ = max over bᵢ=0 of [b·p − g_B(b)],    bⁱ maximizes this expression.

At that face the partial mixing potentials on occupied species equal p−fᵢ1. The probability of all groups with Nᵢ=0 in the original ternary is exp(n fᵢ). Their fractional first moment is bⁱ exp(n fᵢ). This step needs only the dual value and its composition derivative, equivalently the two binary activities at one matching field per face. It does not require a finite polynomial to reproduce an analytic binary function identically on a continuum. For any full binary reference with matching contacts the constraint is necessary.

Subtract the pure contributions from each binary total to get the group mass P_g and fractional first moment Q_g=Σ_{N in g} P_N N/n for each *exact* binary support. Finally subtract all six disjoint categories from (1,x) for the fully ternary category. Every category must have P_g≥0, and Q_gᵢ≥P_g/n for each required species i. If only pure information is used, group all remaining counts together and require 0≤Q_gᵢ≤(1−1/n)P_g. These are necessary occupancy conditions. Negative residual mass and a required species count below one are different failure modes.

## Nearby liquidus

At another feed y and the same temperature let z=p(y)−p(x), t=N·z. Each count has probability P_N exp(t). Hence

    Σ P_N [exp(t)−1] = 0,    Σ P_N t exp(t) = n y·z.

Use ordinary convexity of exp and a global affine minorant for t exp(t). A tangent at d≥−1 has nonnegative slope, is below the function for t≥−1 by convexity, and for t≤−1 is at most the global minimum. Equivalently replace t exp(t) by max(t,−1) exp(max(t,−1)). Jensen on each category yields two convex necessary inequalities. They involve only the three new field components. Arbitrary tangencies give linear inequalities in z using (P_g,Q_g) only.

For multipliers λ,μ≥0 take a tangent to the first function at d_g and to the second at r_g=max(d_g,−1). Put

    A_g = λ exp(d_g) + μ(1+r_g)exp(r_g),
    B_g = λ[(1−d_g)exp(d_g)−1] − μ r_g²exp(r_g).
    (Σ A_g Q_g − μ y) · z ≤ −Σ B_g P_g/n.

If the coefficient differs from a desired direction c, bound the residual using

    (y·p)/yᵢ − pᵢ ≤ zᵢ ≤ −pᵢ.

The upper bound follows by supporting pure faces with zero mixing energy. The lower bound follows from y·z≥0 by convexity together with the other upper bounds. Both also follow directly from the pure probabilities and nonnegative relative entropy. For c equal to each coordinate, substitute the three independent component upper bounds in the monotone maximum over crystal drives. This deliberately favors survival. If every drive is negative at U=T_y−10 K, conventional last melting fails the strict target. The calculation does not need an assignment of the crystal at y.

At the reference T=Tₓ, p(x) comes from invariant coexistence, and a thermal change to y at U must be stated independently. Alternatively at T=U, the continuation is needed only at x. For each fixed trial crystal the Gibbs–Helmholtz loss between Tₓ and U weights the transfer enthalpy by 1/T². At Tₓ a certified upper bound Dₓ on the scaled drive at y requires the corresponding weighted mean enthalpy to be strictly below RDₓ/(1/Tₓ−1/U) for a positive U drive. This is a conditional requirement on the thermal response, independent of the inherited thermal function.

## Interpretation

Failure at all n up to n₀ is a lower bound **within the ideal equal-size model** conditional on the selected reference contacts and phase interpretation. Passing a necessary test at n₀+1 does not supply a liquid or identify a preferred size. No high-dimensional probabilities are fitted to promote a candidate model. Temperatures and widths have the [same qualifications as the underlying measurements](../../cycle1/FINDINGS.md).

## Integer counts and a one-dimensional test

For n=15 all crystals except NaF are excluded at U by [the tangent calculation](../results/associates_verified.csv). Put d=−p_Na(x)−d_Na(U)>0 with d_Na the scaled pure fusion difference. A solution requires z_Na>d. Since x·z≤0 the contrast a=z_Na−x·z>d. Center and rescale the tilt by defining v=(z−(x·z)1)/a. Then x·v=0, v_Na=1. The single parameter h=v_K−v_Cs uniquely determines v and must be in [−13,7] by the pure bounds on z. The actual tilt is a v up to a constant.

Define t_N=d(N−ny)·v, affine in h. The function

    F(s) = Σ P_N t_N exp(s t_N)

is increasing in s (nondecreasing suffices) and zero at s=a/d by the target composition constraint. Consequently F(1)≤0. For each h interval, minimize t exp(t) over the corresponding scalar interval independently for each count. Its minimum occurs at −1 if present and otherwise at the endpoint nearer to −1. Test whether any distribution at x could give a nonpositive weighted sum of these minima. The constraints on the distribution are exactly the known mass and independent component moments of each support category.

For each of 267 intervals, [integer.py](integer.py) constructs a linear lower bound by weighting the known moments. Its check recomputes all 136 count inequalities using intervals, charges the largest coefficient residual against unit total mass and confirms a positive lower bound. The [full table](../results/directions.csv) has minimum margin above 1.05 × 10⁻⁵. Including the earlier test this excludes all n≤15. Integer composition, the pure-state gauge, coexistence, the specified thermal path at x and three binary field contacts at U matter. The bound does not assume a polynomial in the mole fractions.

### How close is the test?

At U choose exchanges q=(z_Na−z_Cs,z_K−z_Cs). Solve for a strictly positive distribution P_N at x using the mass and moments and two linear constraints Σ P_N exp(N·[q,0])(Nᵢ−nyᵢ)=0. Set z_Cs=−log[ΣP_N exp(N·[q,0])]/n. The weights are a_N=P_N exp(−N·p). The pure weights equal one. Since all counts are present, the Legendre transform is strictly convex and smooth in the interior at this temperature. Continuation at x and y uses the inherited change of partial potentials across T. The inherited fixed-feed enthalpies are positive in the relevant window, so the two strict signs bracket the upper crossing. These examples establish only the common-temperature and feed-local conditions, without a guarantee of a physical global temperature-dependent association model or preservation of the entire binary functions.

[Interval examples](../results/count_examples.csv) give valid distributions for n=5 with pure contacts alone and n=16 with the three extra binary contacts. Thus these are **exact minima for the two-feed common-temperature test**, including the low and high liquidus checks at y under the specified continuation. [count_example.py](count_example.py) re-solves for the positive masses by interval Gaussian elimination given the listed supports. A small positive background of 10⁻¹⁵ is assigned to inactive counts. The cap on coefficients is deliberately inapplicable to a mathematical counterexample. These distributions carry many adjustable weights and provide no evidence for a 16-ion molecular species. The sodium result is sensitive to conditions at the KF–CsF, NaF–CsF and NaF–KF binary contacts, as comparing the two minima shows.

At the reference U with the temperature of the invariant allowed anywhere in [841.2,861.2] K, fixed nominal feed compositions and the nominal marker, 1,000 contiguous interval enclosures still exclude all n≤12 with binary contacts and all n≤4 using only pure references. See [slab summary](../results/equal_temperature_summary.csv). Other screen results in [equal_summary.csv](../results/equal_summary.csv) are floating-point diagnostics for selected scenarios and stop at the first open size or 18. They use only the two convex tests and occupancy, without the extra integer argument.

## Separate composition and thermal stress

The stress test uses the reference T=851.2 K exactly. The first two dimensions of the measured ternary composition vary with each mole fraction within ±0.005, maintaining unit sum. The six vertices are permutations of (+0.005,−0.005,0) added to the nominal feed. For the plot vary the horizontal and vertical positions by two pixels using the archived axes and allow KF/CsF in [0.3815,0.3825]. In these tests even a zero pixel shift retains the ratio interval. The liquidus comparison uses a low test temperature rounded downward an additional 10⁻⁹ K. For a binary contact one may vary the scalar RT fᵢ by the stated energy and the first occupied fraction independently. Neither perturbation is presented as a measured error. The thermal stress lowers the transfer-enthalpy loss at y by the indicated amount. All three drive thresholds are checked together.

The [directional proof](MIXED.md) is simpler for equal sizes. For T_N=d(N−ny)·v one must have E[T_N exp(T_N)]≤0. The linear contribution is −n d y·v. For the remainder, use the nonnegative convex lower bound ψ(t)=max(t,−1)exp(max(t,−1))−t. Apply Jensen to each *disjoint* exact-support category and give unaccounted counts zero. For vₖ=1, h=vᵢ−vⱼ, and vⱼ=−(xₖ+h xᵢ)/(1−xₖ), the affine expressions in y are linear-fractional in x and attain extremes at vertices. The uncertain composition-only category bounds follow by enclosing the two endpoint contact masses and compositions, since (P bᵢ−Vᵢ)/(P−Vᵢ−Vⱼ) is linear-fractional in P and linear in bᵢ. Ignore a category when its mass lower bound is nonpositive. All subdivisions evaluate lower bounds with intervals. An open interval stops the exclusion. It does not witness feasibility.

At fixed invariant temperature and nominal binary inputs this simpler test still excludes groups through size ten under the simultaneous assay and pixel stress. With an additional ±100 J/mol contact change and ±0.01 binary fraction change the cap is nine. A further ±5 kJ/mol thermal perturbation lowers it to seven. These stresses are separate from the continuous invariant-temperature calculation. See [summary](../results/uncertain_counts.csv), where 0 denotes KF–CsF, 1 NaF–CsF and 2 NaF–KF. A blank subset uses only pure constraints.
