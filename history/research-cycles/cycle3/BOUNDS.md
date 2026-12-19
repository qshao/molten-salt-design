# Checks on competing liquids and crystals

The key result is that the near-degenerate transition reactions survive independent global support checks. These are numerical bounds with explicit small margins, distinct from the earlier directed interval proofs.

## Crystal

For any trial plane with component potentials d relative to pure solids, the stability difference is a cubic polynomial in composition plus RT Σ yᵢ ln yᵢ. On a subtriangle, bound the ideal term from below by a tangent at a positive point. Express the sum of the polynomial and this tangent in the 10 degree-three Bernstein polynomials using the interpolation matrix on the degree-three grid. The polynomials are nonnegative and sum to one. The minimum coefficient bounds the whole subtriangle. Try two tangents and retain the higher of the two lower bounds. Bisect every edge into four children if inconclusive. This uses the full composition triangle with no assumption about the number of wells. It is independent of the one-dimensional section minimization.

[86 equilibrium planes](results/solid_bounds.csv) pass within 0.001 J/mol after a 0.000001 J/mol guard in binary64. The [checker](certify42.py) also verifies the active values directly. It handles very small Li or K fractions without setting them to zero.

## Pair network liquid

Write P for the probability table of **directed** pairs, symmetric, row sums x. Its off-diagonals are vᵢⱼ. Let Q be another such table with margins z. Denote relative entropy by D and f(p)=Σ p ln p. The mixing Gibbs energy per mole in the six-neighbor network is

    3RT f(P) − 5RT f(x) + 3 Σ vᵢⱼ Δgᵢⱼ.

The same f notation means a sum over all entries of either object. A constant or thermal-only Δg contributes a linear term at fixed T. Each nonlinear binary interaction inside the sum is v times a mean of three coefficients over the restricted 2×2 block. On the four directed cells define U=1/2 on the two cross cells and 0 otherwise, V with values Bᵢ,Bⱼ on the two like cells and zero otherwise. Then v times the mean is s E[U] E[V], where s is the block mass and expectations use the normalized block.

Along a direction δP let h=δP/P in this block. The second directional derivative of s E[U] E[V] is 2s Cov(U,h) Cov(V,h). By Cauchy–Schwarz and the variance bound from the range of a variable its magnitude is at most

    (range(V)/4) Σ_block (δP)²/P.

Add the costs over blocks containing each cell, and use the largest cost. This is bounded by the maximum over diagonal cells since each off-diagonal occurs in just one block. Subtract it from RT and call the positive remainder λ. The sum of the entropic pair term and nonlinear binary interactions has Bregman remainder at least 3λ D(Q‖P). At fixed x the internal problem is strictly convex even with the ternary term, which then is linear in the pairs. This ensures uniqueness of the stationary pair population.

For the ternary interaction write b=8700 J/mol. Its directional remainder is −b δx_Li δv_NK. The two directed cross cells form an event with probability 2v_NK. The relative entropy is at least 8(δv_NK)² by Pinsker's inequality. Reserving fraction ρ of the positive pair remainder and completing a square bounds the combined contribution below by −b²(δx_Li)²/(96ρλ). For the rest use D(Q‖P) ≥ D(z‖x) by summing rows. Set ρ=1/4 with the ternary term, zero without it. For any candidate liquid at z,

    g(z) − z·μ_trial ≥ z·(μ(x)−μ_trial)
       − [5RT − 3(1−ρ)λ] D(z‖x) − β (z_Li−x_Li)² − η.

Here β=b²/(96ρλ), set to zero with the term absent. The trial potential is relative to pure liquids. The linear term uses partials of the energy at the numerical P with its internal coordinates held fixed. The worst residual gradient η covers incomplete convergence in v, using Σ|δv| ≤ 1. At boundaries the expression is understood by continuity. The right side is concave in z so its **minimum is attained at a vertex**. Take x at a subtriangle centroid, check three vertices and subdivide only inconclusive cells.

[20 liquid planes](results/liquid_bounds.csv) cover both reactions, both solid penalties and five networks, full with and without ternary interaction and compressed odd, frozen and thermal with it. [Code](liquid_bound42.py) gives a 0.005 J/mol tolerance with a 0.000002 J/mol floating guard in addition to η. No tested competing liquid improves the common tangent beyond that tolerance. The numerical errors are far smaller than plausible thermochemical uncertainty. These tests concern the specified planes only. They do not prove global convexity of the liquid over every temperature and composition.

## Which reaction is a minimum?

The [additional eight crystal planes](results/soft_rx.csv) for the directional rules with 24.7 kJ/mol use the same Bernstein check. Together with the original 86 this gives 94. The 20 network liquid planes are a subset. The two small-modifier laws have their own [continuous liquid stability test](NETWORK.md). Other exploratory liquids have only the checks indicated in their respective tables.

For a liquid at x and coexisting crystals yⱼ write a row per crystal of Y. Solve Yᵀw=x. The melting reaction is Σ wⱼ Sⱼ → L. A negative w means a crystal is produced on heating as liquid forms. All 47 three-solid solutions have a negative coefficient. A negative coefficient by itself does not preclude first melting of another bulk composition. [invariant_check42.py](invariant_check42.py) constructs an explicit downhill displacement of the liquidus at each of these reactions.

At the other 47 states there are two solids with positive fractions. In independent composition coordinates let L be the liquid Hessian and Sⱼ the Hessian of each crystal at its stationary composition. For the solid precipitation drive the composition derivative is (yⱼ−x)ᵀL. The two derivatives oppose one another because their weighted sum vanishes. Choose a direction u tangent to the coexistence trough so the two derivatives vanish separately. A differential of the optimizing crystal gives dyⱼ=Sⱼ⁻¹L u. In the sum of second derivatives the terms containing dL and the acceleration of the section cancel by mass balance. Differentiating both coexistence equalities and using the weighted temperature derivative −ΔH/T gives

    T″ = (T/ΔH) uᵀ [L (Σ wⱼ Sⱼ⁻¹) L − L] u.

Here ΔH is the liquid enthalpy minus the weighted solid enthalpies, and u has unit length in the three-component composition space. The numerical T″ values are positive. For smallS at W=100 kJ/mol this gives about 3775 K per squared mole-fraction displacement. Each state also passes direct liquidus tests at radius .002 in 24 directions. [All derivatives, heats and neighboring shifts](results/reaction_check.csv). The tests establish local behavior on the checked branches. A global search for every possible topology across all temperatures is outside their scope.

## Can the transition occur for a particular feed?

Let r solve Yᵀr=x and w solve Yᵀw=b for the feed b. At liquid fraction f the solids must have amounts w−fr. Intersect 0≤f≤1 with every component inequality wⱼ−frⱼ≥0. The interval may be empty, start at positive f or include zero. When nonempty, multiplying its length by the positive reaction ΔH gives the equilibrium heat of **this isothermal step** per mole of feed. The surrounding continuous melting contributes additional heat. Finite scanning rates and instrumental broadening prevent direct identification with a whole peak integral. Negative w for an isolated dry decomposition is allowed in this algebra only if a physical interval at positive f exists.

[latent42.py](latent42.py) reports [470 model/feed intervals](results/latent.csv). For 22 nonempty cases in three selected liquids, direct equilibrium solving at T±0.0002 K gives liquid amounts within 0.000168 of both limits. [Check](results/latent_check.csv). At 9 mol% NaCl, the smallS high-penalty crystal gives f=.97864 to .99515 with 0.231 kJ/mol of feed, against .73530 to .95470 and 3.057 kJ/mol for Study 38 with the same crystal. Changing to the lower penalty raises smallS to 1.046 kJ/mol. At 12.6% the high-penalty smallS interval starts at zero and ends at .84664, with 11.84 kJ/mol. Data with phase-specific information around this composition range would discriminate these predictions.
