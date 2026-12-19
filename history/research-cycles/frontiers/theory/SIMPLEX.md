# Interpolation on the salt simplex

Working derivation, 19 December 2026. Fixed pressure and one absolute temperature. [Prior art, Dragomir 2021, ch. 5](https://publications.ut-capitole.fr/id/eprint/44182/1/DragomirRaduAlexandru2021.pdf#page=99) treats an entropic interpolation problem on the positive orthant. The following homogeneous argument gives a simplex formulation and a direct role for binary functions. Use g=Gmix/RT and h(x)=Σx log x. The vector p is the derivative of the extensive perspective of g. Euler fixes the additive gauge, g=x·p. All coordinates are positive except in the separate face discussion.

## A two-sided finite test

Suppose g−mh and Mh−g are convex on the simplex, 0≤m<M, and let C=M−m. At interior nodes define

    zᵢ = (pᵢ−m log xᵢ)/C,    aᵢ=exp zᵢ,    bᵢ=xᵢ/aᵢ.

For any i,j a necessary condition is

    bᵢ·aⱼ ≤ 1.                                                   (1)

Indeed, the support to (g−mh)/C at j and that to (Mh−g)/C at i imply x·log(aⱼ bᵢ) ≤ h(x) everywhere. Maximization over x gives log(bᵢ·aⱼ) ≤ 0. Equality holds on the diagonal. This single inequality per ordered pair includes all intermediate test compositions. Merely checking the linear supports at the nodes is weaker.

Conversely take a compact, downward closed convex K in the nonnegative orthant containing aᵢ for all i and satisfying bᵢ·a ≤ 1 throughout. The downward closure of their convex hull suffices. Define

    F_K(x)=max_{a∈K} x·log a,    g(x)=m h(x)+C F_K(x).

At strictly positive x there is a unique positive optimizer a(x). The optimality condition says b(x)=x/a(x) lies in the nonnegative polar K°={b≥0 | b·a≤1 for all a∈K}. Since a(x)b(x)=x, the entropy inequality is exact, so F_K+F_{K°}=h. Both maxima are convex in x. Thus m and M bracket the curvature in the sense of convex remainders, and each input aᵢ is the unique optimum at xᵢ. By the envelope theorem p=m log x+C log a(x). Local Lipschitz continuity of this gradient on the interior follows from convexity of the two remainders and bounded curvature of h on compact interior balls. The interpolant need not be twice differentiable everywhere. If the curvature bounds coincide then g=mh+affine, checked directly.

## Prescribed pure and binary functions

Take 0≤m<1<M and pure mixing values zero. The pure data contribute the unit vectors to both lists. At a binary edge with a supplied function g_B, the two remainders must be convex on that edge. Use its *binary* tangent vector to construct a_B and b_B as on the occupied coordinates above, extending both by zeros elsewhere. Endpoints have the pure limit for ideal singularities with regular excesses. On one edge the pair tests hold by the same derivation. Different edges share at most one species. Their cross terms obey (1) because a and b have coordinates at most one by the pure inequalities. Interior nodes and edge lists must pass both orders of (1). For example b_B·aᵢ ≤ 1 for all edge points is equivalent to

    x_B·(pᵢ−m log xᵢ) ≤ g_B(x_B)−m h_B(x_B) for all x_B.

Necessity follows from the convex support at i. Sufficiency for that order follows by adding the support of the complementary binary remainder at an arbitrary point and maximizing over the edge. Swap the remainders for the other order. Testing these scalar inequalities amounts to minimizing convex functions on each binary. Pure points are included. Use closed convex hull and downward closure for a continuum of inputs. At boundary x the same primal and polar contacts give exactly the prescribed values. This construction prescribes boundary *values*. Normal derivatives and finite dilution constants require an additional argument.

## Temperature and phase

The test is exact for one common-temperature list of potentials. A liquidus window gives affine constraints in a tangent at a reference temperature only after specifying a thermal continuation and fixing a candidate low-side crystal. All high-side crystal inequalities must hold. The union of possible low crystals is generally nonconvex. A single chosen low crystal is sufficient when feasible but its failure cannot exclude the other choices. A global extension through temperature, curvature away from the reference, smoothness and crystal closure must be checked separately.

## Exact preservation across temperature for an isotropic correction

Take a parent g₀ with lower curvature c₀ I and upper C₀ I on a specified temperature range. A sufficient family is

    g(x,T)=g₀(x,T)−c h(x)+C F_K(x),    0<c<c₀, C>c.

The new Hessian is between (c₀−c) I and (C₀−c+C) I and the dimensionless correction has no temperature dependence. Hmix and Cp,mix therefore remain unchanged, including partial enthalpies. Write qᵢ for the specified tangent correction. Apply (1) to zᵢ=(qᵢ+c log xᵢ)/C. Require C F_K=c h on every binary. For each omitted coordinate this reduces exactly to

    Σ(retained) xᵢ exp(qᵢ/c) ≤ 1,
    Σ(retained) xᵢ exp(−qᵢ/(C−c)) ≤ 1.

In fact the edge input a has coordinates x_B^(c/C), and b has coordinates x_B^(1−c/C). The two inequalities above follow from Hölder duality or the explicit convex minimum. With strict inequalities the full positive orthant portion of the ℓ^(C/c) unit ball can be used as a base wherever interior data permit. A simpler base is its intersection with each coordinate plane followed by convexification. That version may alter normal dilution behavior, which must be checked. The original local separation constraint is recovered from (1) as C tends to infinity, by linearizing the exponentials.

## A collar, smoothing and a directional variant

For strict contact inequalities against each closed binary one can include **all** unchanged parent contacts in a sufficiently thin collar min x≤δ. For the isotropic case this follows by continuity of x^(c/C) and x^(1−c/C) down to zero and compactness. Thus the correction is identically zero there, preserving normal derivatives, all dilution limits and all boundary values. The smallest collar can be extremely thin. The resulting interpolation is C¹ with Lipschitz derivatives locally inside. To obtain smooth interiors in an existence argument, convolve the correction in independent mole fractions with a compact smooth approximate identity after extending by zero outside the simplex. On a slightly smaller collar it stays zero. On the remaining compact simplex the ideal metric is uniformly continuous and positive definite. The Hessian inequalities for the correction hold weakly, so convolution violates the bounds at most by a quantity tending to zero uniformly. Restore each finite node's value and gradient exactly with a smooth cutoff times an affine polynomial inside a fixed small disjoint ball around that node. Its C² norm tends to zero by uniform C¹ convergence. Allow arbitrarily small slack in the final curvature bounds. This preserves exact partial potentials, binary collars, thermal continuation and strict positive curvature if the starting lower bound has slack. This argument gives existence, not a practical smoothing scale or a bound on third derivatives.

More generally subtract B(x)=c h(x)+λ(a·x)²/2 from the parent. Its homogeneous partials are c log x + λ[(a·x)a−(a·x)²/2]. The replacement C F_K must agree with B on all edges. The same collar argument holds by continuity when 0<c<C and the curvature of B is globally in [0,C I], e.g. C≥c+λ(range a)²/4 from the variance bound. Cross conditions with a specified qᵢ are

    y·(qᵢ+∂Bᵢ) ≤ B(y),
    y·(C log xᵢ−qᵢ−∂Bᵢ) ≤ C h(y)−B(y)

for all boundary y. These are two one-dimensional convex minimizations per edge. The two terms preserve all inherited caloric properties. Either construction is a feasibility result with many node variables. No such freedom is allowed for predictive model selection.

## Sharp pair gain for any trial crystal

Ignoring edge values except continuity, take x,y positive and distinct. Put l=log(y/x), ρ=Σ√(xᵢyᵢ), r=√(xy). Define Δ=[p(y)−p(x)−m l]/(M−m). The two cross tests reduce exactly to

    Σ xᵢ exp Δᵢ ≤ 1,       Σ yᵢ exp(−Δᵢ) ≤ 1.                         (2)

The largest possible scaled gain at any neutral crystal w is m w·l+(M−m) S(w), with S the support of (2). The midpoint Δ=l/2 is strict by ρ<1. The dual multipliers α,β obey α−β=1 by stationarity and complementary slackness. If w has all entries positive and Σ xᵢyᵢ/wᵢ≤1, β=0 and Δ=log(w/x). Otherwise let u=(1+2β)⁻¹. Find the unique root in (0,1) of

    Σ √(wᵢ²u²+(1−u²) rᵢ²) = 1.

The left side is concave as a function of u², starts at ρ, ends at 1 and has negative left derivative at 1 in this case. Then

    exp Δᵢ=[u wᵢ+√(wᵢ²u²+(1−u²) rᵢ²)] / [(1+u)xᵢ].

For a pure k, eliminating the other coordinates by Cauchy–Schwarz gives the closed expression

    S(eₖ) = lₖ/2 + arcosh[ρ+(1−ρ²)/(2rₖ)].

For the elimination, fix t=Δₖ. The residual budgets must be nonnegative with product at least (ρ−rₖ)². Equality is achieved by exp Δⱼ proportional to √(yⱼ/xⱼ) for j≠k. Expanding the product gives the stated upper root. This exact support uses constraints over the *whole simplex*, whereas the earlier integrated norm bound applies with hypotheses only on the line segment. The improvement therefore costs an additional assumption. A pure solid on a radial cut saturates the familiar positive-log or zero bound. For multiple phases use convexity of S(w) in w, never assume the same maximizing Δ for every w. A gain attained by a mathematical two-node liquid need not be attained after the binary functions, other records and phase windows are fixed.

## Supporting linear programs

Suppose the full tangent pᵢ at each node is unknown. For every test composition v an equivalent semi-infinite version of (1) is

    v·(pⱼ−pᵢ) ≤ M KL(v‖xᵢ) − m KL(v‖xⱼ).                       (3)

This follows from adding the convex supports of g−mh at j and Mh−g at i. Conversely normalize exp[(pⱼ−pᵢ+M log xᵢ−m log xⱼ)/(M−m)] to find the maximizing v. A finite selection of (3) is always necessary and has an inspectable linear dual. For fixed binary values at a chosen y include both

    m KL(y‖xᵢ) ≤ g_B(y) − y·pᵢ ≤ M KL(y‖xᵢ).

The smallest ratio M/m with positive m can be bounded directly by changing variables to p/m, t=1/m, κ=M/m. Divide all inequalities by m. Temperature and fixed binary values now carry t, and (3) has unit floor. Include bounds on possible m from prescribed binaries or pure anchors. For a necessary exclusion it suffices to require an available solid at a single selected lower edge. For each family of capped solutions use the tangent to *negative entropy* as an upper bound on the scaled fixed-composition drive over a subinterval, checking its two endpoints. A feasible phase diagram is not implied by nonnegative slack in a finite relaxation.

## Numerical bracket for the global spread

For the nominal NaF–KF–CsF data take the stated eutectic composition and the assumed three-solid coexistence at 851.2 K as exact. Use U = 937.671568627451 K, the lower 10 K window of marker 751. All temperatures refer to final melting except the invariant. Subtracting the dimensionless Study 38 free energy at each T leaves a composition-only correction. Preserve the parent binary functions. The positive floor m and ceiling M apply *at U*, everywhere on the liquid simplex in the sense of convex remainders. For m=0 there is no finite spread guarantee.

The point (0,0.6,0.4) and the support at the invariant give m ≤ 0.507958. Assume M/m≤19.528. It follows that M<10.2. At marker 751, all pure gain bounds are increasing with M and decreasing in m. Even with m=0 and M=10.2 the upper bounds on the K, Cs, Na-substituted K and K-substituted Cs drives are strictly negative. Hence only NaF can survive at the lower edge. Its necessary upper curvature exceeds 6.05212. These two elementary reductions permit a finite linear certificate with 1/m<19.528/6.05212. The inputs and signs are checked by [certify_cover.py](certify_cover.py).

Apply (3) and the binary supports to the invariant and records 749–755. Include the high-side trial drives, the low-side NaF at 751 and a low-side candidate at 750. The pure K and pure Cs endpoints are covered in the capped solid solution intervals. Each subinterval uses one tangent upper bound on the entropy contribution to the low-side drive. A positive affine upper bound somewhere implies a positive value at a subinterval endpoint. Each endpoint has its own nonnegative dual sum. For example, a normalized interior test v contributes

    v·(Pⱼ−Pᵢ) + KL(v‖xⱼ) − 19.528 KL(v‖xᵢ) ≤ 0,   P=p/m.

The proof recomputes the coefficients from stored decimal inputs using interval arithmetic, without solving any optimization problem. Pure supports give 19.528 log xᵢₖ ≤ Pᵢₖ ≤ 0. Use these bounds and the bound on 1/m to charge all coefficient residuals. The resulting weighted sums of supposedly nonpositive quantities are strictly positive on all 33 endpoints. The smallest contradiction exceeds 1.91 × 10⁻⁵. Thus M/m>19.528. See the [certificate](../results/cover.json) and [verification](../results/cover_checked.csv).

Conversely m=0.3172, M=6.197 gives M/m<19.53657. All 20 records have a strict witness including the unused 12. See the spread rows in [contacts](../results/total.csv) and [slacks](../results/interval_checks.csv). The supports against the full binary functions are strict and the parent itself lies within these bounds at U. A collar of the unchanged parent therefore exists by compactness, since the ideal singularities have coefficient one and the excess partial potentials are continuous. At other temperatures use the parent change g₀(T)−g₀(U), whose [relative curvature](../results/thermal_test.csv) is within [−0.06,0.09] over 840–1050 K. This gives positive stability throughout. The lower bracket concerns a global ratio across all compositions and directions, not the local condition number at any one composition. The upper example uses free node contacts and an unverified K-rich last phase at 750. It is not a predictive model or evidence of extreme response in a real liquid.
