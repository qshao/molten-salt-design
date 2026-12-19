# What a liquidus pair can require

[Results](README.md) · [Numerical controls](controls.py) · [Original construction](../feasibility/METHOD.md)

## Assumptions and derivation

Take a single liquid at fixed pressure in neutral formula-unit fractions. Write g = Gmix/(RT), p for the dimensionless partial mixing potentials, and H for the simplex Hessian of g at fixed T. At each occupied composition z let I be the ideal metric, with squared tangent length Σvᵢ²/zᵢ. Assume 0 ≤ mI ≤ H ≤ MI along the segment of interest. Extensions to the binary faces use continuity of g. No assumption of ideal excess mixing is involved.

For fixed crystal composition w the scaled precipitation drive is D/(RT) = w·p + a(w,T), with pure standards, substitution penalties and solid entropy in a. Positive drive favors precipitation. If two measured final melting temperatures at x and y are to pass the strict tolerance, set L = Tₓ + 10 K and U = Tᵧ − 10 K. Use this comparison only for L < U and conventional upper crossings. All drives at (x,L) are negative and some drive at (y,U) is positive. Therefore for at least one allowed w,

    w·[p(y,U) − p(x,U)] > Q(w)
    Q(w) = D(x,L)/(RL) − D(x,U)/(RU).

The fixed-w loss Q follows from a thermal continuation. A perturbation of the transfer enthalpy bounded by B J/mol reduces the required right side by at most B(1/L−1/U)/R by Gibbs–Helmholtz. A 5 or 10 kJ/mol stress is an assumption, never an experimental error bar. Temperature-independent shifts to g leave Q unchanged. If the *actual* gain fails this test for every w, that liquid fails the pair even after changing temperature-independent offsets in scaled solid drives. Arbitrary changes to dimensional solid energies can change Q.

Put v=y−x and z=x+sv. Euler homogeneity and Gibbs–Duhem give w·dp/ds = (w−z)ᵀHv. In ideal coordinates the residual curvature after removing mI and dividing by M−m is a positive contraction P. For tangent vectors a and b in these coordinates,

    aᵀPb = [a·b + aᵀ(2P−Id)b]/2 ≤ [a·b + ‖a‖‖b‖]/2.

The case M=m follows directly. Integrating gives the necessary inequality

    Q(w) < m w·log(y/x) + (M−m) F(w)
    F(w) = ½ ∫₀¹ [ ‖(w−z)/√z‖ ‖v/√z‖ + (w−z)·(v/z) ] ds.

The earlier closed form follows by Cauchy–Schwarz on the product of norms. The exact integral can only strengthen it. F is convex in w. For ideal substitutional solids with linear penalties Q is affine, since the solid mixing entropy cancels. The maximum possible margin is then bounded by the larger endpoint margin on each solubility interval. The LiCsF₂ compound has fixed w=(½,0,½) and formation Gibbs energy −22300+18.011T J/mol relative to the pure liquids. The chloride check uses the project's two capped solid solutions. A different nonideal solid requires a new extremum argument.

All tabulated lower bounds on M use m=0, which relaxes the necessary condition. At an exact invariant replace L by the invariant temperature and allow nonpositive drives there. Compute the tangent from the chosen coexisting phases. For a sharper test, retain the negative drive of inactive solids. At U start with the continued drive from x and add MF to each trial. Interpolate F linearly between each pair of solid endpoints, an upper bound by convexity, then maximize the resulting linear term plus ideal solid entropy analytically on the cap. Find the first M allowing a positive result. This sharper test matters on section 8a. A ceiling that survives is only a necessary condition. Numerical quadrature and scalar roots are ordinary floating-point evaluations.

At an invariant x and a fixed composition b on a preserved binary, integration with weight 1−s gives

    m KL(b‖x) ≤ g(b,U) − b·p(x,U).

Consequently the ratio of the lower bound on M to the upper bound on m limits the **global** curvature spread at one temperature. The large and small curvatures may be at different compositions. No local condition number follows. Use b=(0,.60,.40) for the original NaF–KF–CsF test. For the transfer table take the smallest ratio on the three edges at first fractions .25, .50, .60 and .75. A single binary point suffices for any stated exclusion. Do not combine a stressed ceiling with an unstressed floor.

## Distinct events and checks

* **Upper crossing.** [audit.py](audit.py) reconstructs the Study 38 scalar Gibbs energy using archived coefficient arrays, differentiates the extensive function by complex increments, and directly maximizes the solid drives. [validate_pairs.py](validate_pairs.py) checks 61 nominal feeds, 21 temperatures per feed for drive trends, and 101 path locations on each most demanding non-invariant pair. These are sampled checks. SP uses the archived potential routine. The pair tables compare overlapping observations and are unsuitable as independent replicates.
* **Invariant.** In Na/K/Cs order, write r=p+d with d the pure liquid minus pure solid difference divided by RT. Coexistence gives rNa=0, u=exp(−24770/RT), rK=log(1−u), v=exp(rK−10448/RT), rCs=log(1−v). Both substitutions are within their caps. The matrix of coexisting compositions has positive barycentric weights at the nominal feed. In Li/K/Cs order assume LiF, KF and LiCsF₂. Their amounts are .210, .300 and .490 per mole of formula units. Check rLi=rK=0, pCs=2(−22300+18.011T)/(RT)+dLi and all remaining drives nonpositive. Exact coexistence is a stronger assumption than a measured temperature within 10 K.
* **First melting.** A liquidus bound cannot be applied to an onset. On a common full-dimensional solid facet, a small amount of either interior feed can be used to form the other with the residual still on the facet. A strictly lower free energy from any melted state at one feed then transfers to the other. At 709.65 K the independent balance for 515 and 518 gives 0.510558 of feed 515 plus 0.420075 LiRbF₂ and 0.069367 Na-rich solid for feed 518. The 21 K separation implies at least 10.5 K worst error if both are first melting with this facet. See [facet proof and limits](../cycle1/FACET.md).
* **Controls.** A binary ideal solution attains the increasing endpoint bound exactly. Its decreasing endpoint gives zero upper gain. A one-solid constant-enthalpy synthetic example passes at the true temperatures and fails after raising the hotter record by 50 K. Another 100 known convex quadratic-plus-ideal liquids pass using the variance bound for the quadratic. An independently optimized two-branch tie checks the gradient. No checked pair of two passing predictions was excluded.

## A directional construction on LiF–KF–CsF

Use the original regularized maximum with a zero branch and temperature-independent functions

    fⱼ(x)=x·qⱼ − 0.38 KL(x‖Xⱼ) − (3.8/2)[a·(x−Xⱼ)]²
    a=(1,−0.2,0) in Li/K/Cs order
    Φ=max over u≥0, Σu=1 of Σuⱼ fⱼ + (2h/3)(1−Σuⱼ^(3/2)), h=0.00003.

The ratio and magnitude were explored using both sections. They are mathematical choices without a molecular identification. [extension.py](extension.py) solves for local plane shifts with separation slack. At each upper marker it requires negative drive for every crystal at T+9.75 K and at least one specified positive trial at T−9.75 K. The selected trial can differ from the maximizing phase. The invariant is imposed exactly. For each omitted species, 0.38 log Σ Xⱼᵢ exp(qⱼᵢ/0.38) over the retained species bounds the branch from above on that face. The extra quadratic can only lower it. All bounds are below −h and all local separations exceed h. This preserves a neighborhood of every binary, the pure anchors and the specified tangent corrections.

The optimal weights are squared positive parts of (fⱼ−λ)/h with normalization fixing λ. At least one weight is positive, so the implicit function theorem gives continuously differentiable weights, including at entry or exit of a branch. The Hessian of Φ is the weighted branch Hessian plus a positive semidefinite response from the convex maximum in branch values. [directional.py](directional.py) subtracts 3.8 aaᵀ in the archived outward-rounded C++ interval calculation and checks the remaining parent curvature exceeds 0.385 ideal throughout all 30 ten-kelvin slabs. Hence the corrected liquid retains at least 0.005 ideal on 650–950 K. This is a conservative lower bound. It concerns composition stability under the inherited coefficient convention. The correction RTΦ leaves enthalpy and heat capacity unchanged. [Interval log](results/directional.csv)

For each of the 28 feeds use the pure fusion enthalpy h−cT²−eT+2f/T, increasing on this range. Each pair H increases with T by the inherited nonnegative pair heat capacities. In a slab use its lower endpoint for Hx and its upper for −xᵀHx/2. Add the analytic radial and block partial enthalpies. For the compound add 22300 J/mol to its weighted liquid mixing enthalpy. For mixed crystals check both endpoints of the linear enthalpy. A positive lower bound makes the scaled drive strictly decreasing. When the lower bound A is nonpositive, bound the drive throughout the slab by its starting maximum minus A(1/Tlo−1/Thi)/R. Such branches remain inactive with scaled upper bound below −0.51 in these examples. This establishes numerical upper-root checks on the stated interval even when a minority species has negative transfer enthalpy. Only the composition bound uses outward rounding. Interpolated curve scans are numerical diagnostics.

For each withheld section, recompute every plane using only the other section and the common eutectic. The same direction, width and penalties are kept. These are retrospective tests after examining both sections. The construction uses 84 plane entries for 28 records, before constraints. It is outside the predictive parameter limit.
