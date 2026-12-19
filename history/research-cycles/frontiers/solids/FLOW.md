# A collective obstruction to fitting independent liquidus pairs

## What is new in this investigation

At fixed pressure, ask whether an unknown last solid at a hot feed y can satisfy several liquidus inequalities. The same fixed-crystal witness must work against every fully melted feed. Even if a crystal passes every two-feed upper bound, the potential differences must **all** come from one liquid. The distinction matters in three components. We give a four-feed numerical counterexample with checkable inequalities using no assumed solid list, pure standards, binary model or measured heat input. The question of historical priority remains open.

## Temperature inequalities

Take neutral formula units. For a fixed composition w of a candidate solid write the dimensionless precipitation drive as d_w(x,T)=w·p(x,T)−s_w(T), relative to pure liquid standards. The vector p is the extensive derivative of the dimensionless liquid mixing Gibbs energy g. Suppose xᵢ is fully melted by Aᵢ and y still admits precipitation at B>Aᵢ. For ordinary upper crossings and strict 10 K errors choose Aᵢ=Tᵢ+10 and B=Tᵧ−10. If liquid instability, glassy behavior or another event is responsible, the assumptions require review.

For the winning crystal assume scaled loss on heating at the cold feed at least h(1/Aᵢ−1/B)/R. By Gibbs–Helmholtz this is an inverse-temperature weighted **mean** transfer heat lower bound on that path. It need not be the same as the actual differential heat at a melting point. Using the same w means even if the solid is a solution its *particular* composition at y has to be an available competitor at xᵢ. For a decomposing solid one may use the stable all-solid hull at that composition along the path.

    w·[p(y,B)−p(xᵢ,B)] > h (1/Aᵢ−1/B)/R.

Assume that at B the curvature of g is between m and M times the ideal curvature over the simplex. Use r=m/M, 0≤r<1, and bᵢ=R/(1/Aᵢ−1/B) in kJ/mol. The scale of interest is h/M, also in kJ/mol. Let

    lᵢ = log(y/xᵢ)
    zᵢ = {[p(y,B)−p(xᵢ,B)]/M − r lᵢ}/(1−r),    z_hot=0.

From [entropy interpolation](../theory/SIMPLEX.md) the complete set of ordered constraints is

    Σₖ xᵢₖ exp(zᵢₖ−zⱼₖ) ≤ 1                                    (1)
    bᵢ w·[r lᵢ+(1−r)zᵢ] > h/M.                                 (2)

In (1), include y as a node. Only cold feeds enter (2). Equations (1) suffice for interpolation at one temperature in the convex remainder class with free offsets. An extension over temperature, specific binary functions and solids still needs independent justification. Failure here is decisive under the assumptions. Success alone has no predictive guarantee.

## Comparison with separate pairs

Keeping only inequalities (1) connecting each i with y gives a convex set for each zᵢ. Its support Sᵢ(w) has an explicit formula in the [two-feed proof](../theory/SIMPLEX.md). Thus an upper bound on h/M is

    max_w min_i bᵢ [r w·lᵢ + (1−r) Sᵢ(w)].

Swapping min and max weakens it further by allowing a different crystal every time. For the stronger pair calculation subdivide the crystal simplex. Each support is convex in w and therefore below the linear interpolation of its vertex values. The maximum of the minimum of these linear interpolants is an LP upper bound. A trial w gives a lower bound on the relaxed maximum. See [binary and simplex calculations](ceiling.py). In binaries one scalar root or a pure terminal suffices for r=0. For the 391 panel 304 targets have at least one colder comparator. At nominal compositions and r=0, 12 require h/M below 5 kJ/mol, 52 below 10. These counts are stress scenarios. The presence of one very weakly melting crystal could invalidate a chosen heat threshold. [All records](../results/solids/ceiling.csv) · [Separate panel and threshold counts](../results/solids/ceiling_summary.csv).

For the full calculation a fixed w makes (1) and (2) convex constraints in the z variables. In a crystal subsimplex with vertices v permit a separate zᵛ for each vertex, scaled by weight aᵛ≥0. Impose perspectives of (1) and require the weighted sum of the gains in (2). This contains the case zᵛ=z and gives a numerical upper bound. At a trial w the fixed-crystal problem supplies a lower value. Moving very slightly toward zᵢ=lᵢ/2 enforces strict guards. Subdivide by longest-edge bisection, pruned by the separate pair calculation. The perspective relaxation becomes exact in the limit since the allowed zᵢ are bounded and their feasible set is convex. The weighted average z̄ can be used at a single w with an error bounded by the cell diameter times a constant depending on the fixed inputs. [Numerical search](joint.py) · [Sensitivity calculations](probes.py) · [Raw values](../results/solids/joint.csv). The tabulated m column here is the ratio r. Cone objective values are exploratory. The following upper bounds are independent of solver tolerances.

## A checkable bound without solving the problem again

Choose weights tᵢ≥0 summing to one on the cold observations. Write qᵢ=tᵢ bᵢ. For one trial crystal v, send nonnegative vectors fᵢⱼ on the ordered node pairs with net outgoing vector qᵢ v at each cold node. The hot node receives the total. By (1), for each vector of mass d>0,

    fᵢⱼ·(zᵢ−zⱼ) ≤ d KL(fᵢⱼ/d ‖ xᵢ).

This is the elementary log-sum inequality. Add the inequalities and use cancellation. The weighted average of the gains is at most

    r Σ qᵢ v·lᵢ + (1−r) Σ d KL(fᵢⱼ/d ‖ xᵢ).                   (3)

Construct a flow for each vertex of a crystal triangle using the same t inside that triangle. For any fixed feasible z the weighted gain is linear in w. Thus the largest of the three bounds covers the whole triangle. Different triangles can use different t. A complete binary tree of bisections covers every crystal composition. A flow need not be optimal. The solver proposes the weights and edges. Verification parses them as exact rationals, normalizes the observation weights, then balances any residual with a nonnegative one-component edge to or from the hot node. This pays an explicitly included KL cost. Logarithms and exponentials use 48-digit interval arithmetic. The checker reconstructs every input from the axes, verifies every subdivision and requires no LP or conic solver.

## Nominal NaF–KF–CsF example

From the [archived plot](https://www.osti.gov/servlets/purl/3028744#page=19) in NaF,KF,CsF order, use T in K. Axis origin and replot source are documented in [the earlier reading](../theory/INVARIANTS.md) and [pixel file](../../../mathematical-thermodynamics/overlap36/inputs/iso_pixels.csv). Normalize the listed ratios K/Cs of .382 and .6525 exactly. The 851.2 K datum need only be fully liquid by 861.2 K. No exact three-crystal coexistence is imposed.

| Id | Role | Reported temperature | Composition |
|---|---|---:|---|
| 15 | Ref. 56 cold | 851.2 | .24000, .21000, .55000 |
| 749 | 10a cold | 874.755 | .18241, .22599, .59160 |
| 752 | 10b cold | 874.096 | .24869, .29666, .45465 |
| 750 | 10a hot | 898.652 | .20304, .22029, .57667 |

| r | Verified pair witness above | Example h/M | Verified common-liquid ceiling below | Triangles |
|---:|---:|---:|---:|---:|
| .150 | 20.845803 | 19 | 18.843468 | 5 |
| .200 | 17.838237 | 17 | 16.751587 | 5 |
| .225 | 15.822319 | 15 | 14.968150 | 7 |

Each row has a single w exceeding the threshold against all three independent two-feed tests. For M=1 each pair also allows the same hot scaled tangent log(y)/2 for the entropy remainder, and all pure mixing values zero. The cold tangents in the separate tests need not satisfy (1) against one another. The full bound (3) excludes **every** w under the stated thresholds. This distinguishes a limitation of independent pair tests from bad numerical convergence.

[Construction](flow.py) · [Certificate](../results/solids/flow.json) · [Independent verifier](check_flow.py) · [Checked bounds](../results/solids/flow_check.csv). Run python check_flow.py here with mpmath installed. The code checks the rounded bounds too.

## Scope of the conclusion

- The thermal and curvature thresholds demonstrate separation. They were chosen after exploring this graph. Neither h nor r has been measured in this example. The individual witnesses establish feasibility of the *pair constraints*. No thermal completion or physical phase diagram is claimed.
- For r=.15 the numerical optimum is between 18.725 and 18.727. Adding only .25 K allowance to each side permits a numerical witness above 19.31. Removing 749 preserves the nominal separation. Removing 15 or 752 raises the relaxed common value to about 115 or 23 respectively. Replacing 15 by the two alternative reported eutectics gives 24.69 and 4.65. These are conditional tests with different feed sets. Source uncertainty can easily dominate the numerical gap.
- On neighbor 751 the pair and common calculations agree closely. The numerical upper estimate at r=.5 is 3.273. For a fixed parent an independent linear test using all cold feeds requires a common lower heat bound below 1.787 (Study 38) or 1.933 (SP) kJ/mol. The [actual-temperature test](WINDOW.md) constrains a different heat.
- The primary value is methodological. A study of competing sources should identify high-leverage positions, distinguish thermal events and re-evaluate the full inequalities under plausible shared source shifts. A missing crystal or a collective molecular mechanism has not been identified.
