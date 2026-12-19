# Bounding the heat of an unknown last crystal

## A finite test using only the liquid

Consider one chemical system, ambient pressure, a stable homogeneous liquid and the conventional final melting event. Let pᵢ be its vector of partial mixing Gibbs energies in J/mol at feed xᵢ and temperature Aᵢ. The sample must be fully liquid at Aᵢ = measured Tᵢ + 10 K if it meets the primary target. Any higher Aᵢ is also available if the feed remains fully melted. Requiring the sample to be completely liquid is substantive. Reinterpretation of a lower arrest as an onset removes this constraint.

Let B be the lower edge of a different marker j, or the true final melting temperature somewhere within its interval. At the lower edge some solid wins. At final melting a last solid ties. Write w for its formula-unit fractions. Allow any w in the simplex, even a composition of a solid solution. Write S(T) for solid formation Gibbs energy relative to the pure liquids at w. The following assumptions suffice.

- The all-solid state at w has a well-defined Gibbs energy over the comparison interval. One may continue a branch or take the equilibrium all-solid hull at fixed w. At B use the state favoring precipitation or one of the coexisting active states. At solid phase changes the lower envelope can have downward corners.
- The difference between the weighted pure liquid heat capacities and the solid capacity is at most K. Thus S(T)−K T log(T/T₀) is concave. K=100 J/mol/K is an exploratory ceiling applied through the interval from B to each Aᵢ. This is deliberately generous relative to most pure liquid capacities at melting in the [archive](../../../mathematical-thermodynamics/overlap36/inputs/janaf.csv). Uniform pure liquid extrapolations and nonnegative solid capacity remain hypotheses. Separate 0, 50, 150 and 200 tests are recorded.
- No bound on the liquid's mixing enthalpy is needed when the liquid equation is prescribed. At an inactive feed the requirement pᵢ·w≤S(Aᵢ) follows from stability against an infinitesimal amount of that solid assemblage. At the tested event S(B)≤pⱼ(B)·w.

Let hⱼ=pⱼ−B∂pⱼ/∂B, and H=hⱼ·w−[S(B)−B S′(B)]. H is the heat of transfer, including the pure fusion contribution. For a solid tie use the selected branch's supergradient. With r=Aᵢ/B the tangent inequality for the corrected S gives

    pᵢ·w ≤ r S(B) + (1−r)[hⱼ·w−H] + K φ(Aᵢ,B)
    φ(t,u) = t log(t/u) − (t−u).

Substitute the upper bound on S(B). Both signs of 1−r are allowed. Maximize H subject to w≥0, Σw=1 and these linear inequalities. The number of equations grows with the measurements. Variables are w and H only. Each w is another possible phase identity. We allow completely new phases, without changing the overall reference. A finite optimum is an upper bound even when all existing mixed solids are removed. An unbounded objective is inconclusive.

A short proof uses weights λᵢ≥0 summing to one. Write Ā, p̄, φ̄ for their averages over liquid states with Ā<B. Then

    H ≤ max over species l of N_l(B)/(1−Ā/B),
    N(B) = (Ā/B)pⱼ(B) + (1−Ā/B)hⱼ(B) − p̄ + K φ̄.

The best weights give the finite LP dual optimum. Any admissible weights prove a bound. Dropping small multipliers is allowed if the remainder is renormalized and rechecked. [Code](support.py) · [Individual numerical dual weights and bound in kJ/mol](../results/solids/support.csv) · [Totals](../results/solids/support_summary.csv).

## Entire unknown temperature window

The edge H at observed T−10 is useful in a screen. A test for a small **actual melting** heat requires coverage through T+10. With fixed comparison points and weights,

    N′_l(B) = (1−Ā/B) [K + ∂hⱼ,l/∂B].

For B∈[b,u], enclose the bracket above by a nonnegative C_l. Then

    N_l(B) ≤ N_l(b) + C_l [B−b−Ā log(B/b)].

After division by 1−Ā/B, the right side attains its maximum at an endpoint. To see this, use the increasing variable z=1−Ā/B. The numerator is convex in z since its derivative is C_l z B²/Ā. A convex combination divided by a positive affine denominator is bounded by the larger of the endpoint ratios. The same weights may be used through a small interval before selecting new ones. This proof avoids root tracking, a grid in the unknown melting point or an assumed sign of the solid formation heat. The calculation uses all species in the maximum.

[Interval code](window.py) reconstructs the binary or ternary liquid from the archived arrays for selected fluoride systems. SP uses the polynomial composition term with temperature-linear energy. Study 38 uses analytic derivatives of the two-state energies and the archived curvature functions. Every nonzero term has its own capacity interval. The pure references cancel in p and h. The archived floating coefficient values, the tabulated temperatures read as decimals, the archived feed decimals normalized to sum one, and the shared R are the inputs. The original supports and liquid partials are checked against the earlier implementation. The linear program supplies weights only. Widths, temperature and sign checks use outward interval calculations in this selected test. Comparison with the common liquid or the stricter of two proofs is legitimate. A larger reported upper bound after adding a constraint can reflect different, suboptimal weights.

## Evidence on nominal compositions

At the lower edge, 67 Study 38 and 52 SP feeds are underpredicted by at least 10 K. Of these, the **same eight** (54–57, 100, 109, 750, 751) need H below 10 kJ/mol at that edge for any newly proposed winning solid under K=100. Six need less than 5. Other feeds have large or unbounded allowances. A zero heat floor alone excludes none by this LP with K=100. For the separate 29-row numerical panel no underpredicted point fails the 10 kJ/mol screen. Twenty-four entries overlap the main table. No pooling is appropriate.

At the upper edge 79 Study 38 and 83 SP feeds are overpredicted. On 51 and 65 respectively a **pure** crystal already has positive drive, even without any mixed solid. A richer solid list can only increase the maximum drive. Some of these are supports used in tests elsewhere, e.g. feed 15 is already inconsistent with both fixed liquids and pure NaF. In that case the new-solid inequality diagnoses what the liquid part would demand even in a relaxed problem which ignores the pure drive. It does not imply that a small H would suffice.

| Feed | Study 38 ceiling at actual contact | SP ceiling | Smaller sampled existing heat |
|---|---:|---:|---:|
| 750 NaF–KF–CsF | 2.097 | 2.297 | 20.10 |
| 751 same system | 4.453 | 4.449 | 20.59 |
| 55 NaF–CsF | 3.069 | 3.089 | 22.72 |
| 57 same system | 0.107 | 0.112 | 21.83 |
| 100 LiF–CsF | 2.262 | 2.124 | 11.02 |
| 109 same system | 0.507 | 0.398 | 11.51 |

Units kJ/mol. Bounds rounded up. Use 16 subdivisions and the optional fully-melted comparisons on already liquid samples. Existing heats use fixed pure, mixed and stoichiometric drives at the lower edge, center and upper edge. They are **model outputs**, including hypothetical phases away from equilibrium. A peak integral is generally not the last-crystal differential heat. The tiny id 57 result is not robust to composition uncertainty. In particular it treats two graphic positions from the same historical source as distinct exact constraints. [Independent check of that issue](NA.md).

The numerical result for 750 with only the usual cutoffs and four subdivisions is ≤2.407 and ≤2.348 for Study 38 and SP. Omit 15 from its supporting observations and these ceilings rise to 50.35 and 53.94. Omit the other 10a observations instead and the ceilings become 10.73 and 12.32. Retaining all, raising K to 150 and allowing extra supports gives ≤2.462 and ≤2.710 with eight subdivisions. For 57 removing both historical replots gives ceilings 25.67 and 30.49 with four subdivisions and cutoff supports alone. The [full calculations](../results/solids/refine.csv) separate source and thermal assumptions. Omissions change conditioning information only. The target remains in the test.

[Four-interval check](../results/solids/window_summary.csv) · [Derivation data](../results/solids/window.csv) · [Additional supports](refine.py) · [Their weights and bounds](../results/solids/refine_proof.csv) · [Existing heats](../results/solids/existing_heats.csv). Outputs of the interval code are in J/mol. The wide scenario adds reported temperature widths to each side when available and leaves all other inputs at the nominal 10 K allowance. This sensitivity is distinct from checking actual residuals against widths.

## Verification

[Checks](check_window.py) compare partial heat capacities with numerical derivatives, recover an analytic constant-capacity example on random inputs and test ten synthetic model liquidus targets in three chemistries. All ten true transfers pass, two trivially since the objective has no finite bound. [Positive controls](../results/solids/synthetic_solid.csv). The one-solid constant-capacity example would fail if the required heat were increased beyond its attained equality at that given composition. [Analytical alternative independent of a parent equation](NA.md).
