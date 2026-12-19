# Feasibility test and checks

[Findings](README.md) · [Cycle 10 path inequality](../cycle10/REVIEW.md) · [Inherited numerical model](../cycle1/FINDINGS.md)

Use fixed pressure, neutral salt formula units and the archived pure functions. Let x be NaF/KF/CsF mole fractions and g the mixing Gibbs energy divided by RT. A plane p(x) is the vector of dimensionless partial mixing potentials with g=x·p. Write D for solid precipitation drive per mole. Each trial solid has D/(RT)=w·(p+d)−b/(RT)−Σwᵢ log wᵢ, where d is the pure liquid minus pure solid Gibbs difference divided by RT. Positive D favors precipitation.

The phases are NaF, a K-rich phase with 0–5 mol% NaF and a Cs-rich phase with 0–25 mol% KF. Their substitution penalties are 24,770 and 10,448 J/mol of solute. These are the inherited assumptions. They need independent verification. The analysis treats the 19 upper symbols as conventional last melting and the reported invariant as coexistence when constructing the examples.

## Necessary inequalities

Let m and M bound the Hessian of g below and above in the ideal tangent metric Σvᵢ²/xᵢ. For arbitrary compositions x,y the Bregman remainder satisfies

    m KL(y||x) ≤ y·[p(y)−p(x)] ≤ M KL(y||x).

It follows by integrating the Hessian along the segment with weight 1−s. At a pure or binary y use its specified value of g(y) in place of y·p(y). Relative curvature means a directional second derivative divided by its ideal value. The maximum and minimum over all compositions need not occur at the same point.

[screen.py](screen.py) sets up necessary plane inequalities at 937.6715686 K, all ordered feed pairs, the pure limits and 19 interior samples on each binary. Temperatures are linked by the Gibbs–Helmholtz equation. A partial enthalpy deviation bounded by B J/mol permits at most B |1/T−1/T₀|/R deviation in a scaled potential from the reference continuation. We relax those uncertainties independently in the favorable direction. Unknown experimental widths remain unknown. The unperturbed comparison uses B=0. A 5 or 10 kJ/mol perturbation is a hypothetical stress.

The finite linear programs impose disappearance at every high edge Tᵢ+10 and precipitation only at the low edge of 751. This relaxation can exclude candidate ceilings but cannot by itself establish a solution. Eight subintervals per solid solution give necessary high-edge tests at all knots. For the low edge replace the convex solid function by each midpoint tangent. If any solid has positive drive there, at least one affine upper bound is positive at an endpoint of its subinterval. Enumerate both endpoints for every tangent. The LP minimizes M for each relaxed problem. Dual and primal residuals are checked for successful solves. No excluded branch claim depends solely on a floating-point infeasibility status.

For the stronger analytic test take L=Tᵢ+10, U=Tⱼ−10 with L<U. Let Q be the loss in D/T at i for fixed w from L to U. If w can survive at j, the composition gain at U must exceed Q. Apply the [cycle 10 bound](../cycle10/response.py) to g minus m times ideal mixing. Write v=y−x, ℓ=log(y/x), using 1/xᵢ for ℓᵢ/vᵢ at equality. A necessary inequality is

    Q − B(1/L−1/U) < R [m w·ℓ + (M−m) F(w)]
    F(w) = [√((Σ wᵢ² ℓᵢ/vᵢ−1)(v·ℓ)) + w·ℓ]/2.

For fixed M, the right side minus the left is convex in w. The square root is proportional to a path norm of (w−z)/√z and Q is affine since the ideal solid entropy cancels. Consequently the entire solid solution fails if both endpoints fail. For each competitor feed use the weaker endpoint threshold in each solid family, then take the strongest comparison across feeds. [limits.py](limits.py) handles both thermal references. Reported phase thresholds allow reoptimization of the last solid.

For a true invariant at t, solve all three solid drive equalities for p and check the phase fractions. At 851.2 K the resulting molar fractions of NaF, K-rich and Cs-rich solids are 0.23834, 0.05510 and 0.70657. Project p to T₀=937.67 K using the specified thermal reference. Put y=(0,0.60,0.40) and keep its binary Gibbs function fixed. Then

    m ≤ [g(y,T₀)−y·p(x₁₅,T₀)]/KL(y||x₁₅).

This upper bound on a common floor and the lower bound on M toward 751 give the [required spread](results/edge.csv). The fixed binary point suffices. The numerical search for a slightly better point is optional. At three selected invariant temperatures these are separate conditional results, without claiming a continuous minimum over the temperature band.

For the shape test, at the exact plotted ratio r let y=(0.24,0.76r/(1+r),0.76/(1+r)). To avoid any drop from 750 to y, y must still precipitate at T₇₅₀−10. Apply the analytic bound from 15 to y, not from 15 to 750. Use the [digitization axes](../../mathematical-thermodynamics/overlap36/inputs/iso_axes.csv) for the 500/408 K per vertical pixel. The assay sensitivity enumerates the six permutations of (+0.005,−0.005,0). These finite scenarios do not exhaust the uncertainty set.

## Sufficient construction with preserved binaries

A feasible list of planes alone does not prove an extension exists. We therefore construct a continuous composition surface. Let g₀ be the dimensionless Study 38 liquid and Xⱼ the record compositions. Use the following auxiliary branches and a zero branch.

    f₀(x)=0
    fⱼ(x)=x·qⱼ − c KL(x||Xⱼ),    c=0.5
    Φ(x)=max over p≥0, Σp=1 of Σpⱼ fⱼ + (2h/3)(1−Σpⱼ^(3/2))
    g(x,T)=g₀(x,T)+Φ(x).

Here p denotes the auxiliary simplex weights only. Optimal weights are [max(fⱼ−λ,0)/h]², where λ normalizes the sum. They vary continuously with continuous first derivatives, including at zero weight. Thus Φ is twice continuously differentiable in the interior. A branch winning by more than h is exact locally. Choose h=0.001 for seven records and 0.0001 for twenty, below their computed slacks. These choices serve the existence proof only. They can produce excessive curvature.

[witness.py](witness.py) finds qⱼ by maximizing a common separation slack under linear inequalities. Each branch must dominate zero and the other branches at its own composition. The zero branch must dominate each fⱼ on every binary. On the binary retaining species in B the exact maximum of fⱼ is

    c log Σᵢ∈B Xⱼᵢ exp(qⱼᵢ/c).

Add a supporting point at each violating maximizer until all tests pass. On a whole neighborhood of every binary and vertex the correction vanishes, preserving dilution limits as well. Around Xⱼ the added partial potentials are qⱼ because KL and its tangent derivative vanish there. Enforce the eutectic plane at 851.2 K. Elsewhere impose one sufficient positive trial drive at Tᵢ−9.5 and all drives negative at Tᵢ+9.5. Separate any violated high-edge constraints by continuous solid maximization. The 0.5 K buffer is numerical headroom. The strict target remains 10 K.

For the saved examples use a Cs-rich trial with 15% KF at 749 and 750 and pure NaF for the other upper symbols. Actual maximizing phases may differ. The [slack study](results/slack.csv) includes K-rich alternatives with 3% NaF, potential variations in c and failures for those restricted constructions. The numerical planes are free variables indexed by data, **21 or 60 entries** before constraints. This is a mathematical feasibility calculation outside the model budget. The planes are unavailable at an unknown feed without the construction and are not transferable molecular parameters.

## Stability and thermal verification

[bound.py](bound.py) uses the archived outward-rounded [C++ enclosure](../cycle1/directed.cpp) and [coefficient generator](../cycle1/directed.py) in a temporary directory. Only the initial box is restricted, by setting Li and Rb fractions exactly zero in L/N/K/R/C order. For all 21 ten-kelvin intervals from 840 to 1050 K the parent mixing curvature exceeds 0.66 ideal across the entire NaF–KF–CsF triangle. [Interval log](results/face.csv)

The Hessian of the regularized maximum is the weighted Hessian plus a positive semidefinite term from changing weights. Every nonzero branch contributes −c times ideal. Hence total curvature is bounded below by 0.16 ideal throughout this range, extending to occupied directions on the faces. This excludes liquid–liquid separation for the constructed liquid. It does not compare against unmodeled solids. The verification also tests 160 mass-balanced splits for each construction and finite differences of the gradient and Hessian.

Since the dimensional correction is RTΦ(x), its enthalpy and heat capacity contributions vanish exactly. To establish conventional upper roots, bound −T²∂(D/T)/∂T for each fixed trial crystal. The pure terms are h−cT²−eT+2f/T from the archived standards, increasing here. Pair enthalpies Hᵢⱼ increase with temperature because their heat capacities are nonnegative. The partial pair term is (Hx)ᵢ−xᵀHx/2, bounded below by the row minimum at 840 K minus the maximum coefficient at 1050 K divided by three. The coherent radial partial is nonnegative. The nonnegative block polynomial contributes at least −2 max Cᵢⱼ. Subtract the substitution penalty for mixed crystals. The smallest conservative [transfer bound](results/thermal.csv) exceeds 4.7 kJ/mol. Thus every D/T decreases and a sign change gives a unique upper root within this interval. This argument concerns Study 38 and the two constructions. The SP roots are numerical controls.

[review.py](review.py) reloads each saved plane, recomputes exact binary and local margins, brackets every crossing within the strict window, verifies the invariant and compares results across panels. [construct.py](construct.py) samples 601 points per cut, with Hessian eigenvalues at T₀. The finite curve scans cannot certify the absence of smaller-scale turns. Only the composition stability bound uses outward-rounded interval arithmetic. The remaining numerical margins and roots use double precision.
