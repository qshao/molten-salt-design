# Which cluster equations can be ruled out together?

An individual population law can fail through a poor choice of populations. Here all allowed populations may vary, even far beyond our ten-coefficient budget. This is a necessary-condition test over a superset of candidates. No values of the unknown populations are fitted to data. We use the [source analysis](../cycle1/FINDINGS.md), [fixed criteria](../PROTOCOL.md) and the inherited solid descriptions.

## Class of equations

For a ternary with mole fractions x, sample n cation sites independently in the reference ensemble. Let k be a count vector with three positive entries summing to n and pₖ(x) its multinomial probability. A block of additional configurations contributes

    Δg = −RT ln Z / s,     Z = 1 + Σ pₖ wₖ(T),     0 ≤ wₖ ≤ W.

Each count vector can have a different spectrum of energies and degeneracies. The same count vector on two feeds must have the same weight at the same temperature. Summing over all arrangements with those counts gives their conditional mean weight. A free-energy partition consuming s formula units per independent block gives the divisor s. The calculations use s = 6 to match the inherited count convention. Larger s only reduces the available contrast. Here W = 6 permits six additional states of unit statistical weight per neighborhood or any redistribution within that upper bound. Strongly favorable levels can have larger weights. The smaller cap 0.125 rounds up the inherited Na/K/Cs interchange factor 0.12483. The pre-existing Poisson occupancy and its residual terms are separate baseline choices.

Vanishing when a species is absent preserves all binaries. Degree elevation preserves the bounds. For m < n, first draw n samples, then randomly choose m without replacement. Conditional expectation of the smaller-shell weight given n counts is a convex combination with composition-independent coefficients. This includes any mixture of lower orders inside a single partition, with a common bound W and the same temperature constraints. It also covers smaller n whenever the larger n is excluded. Adding independent log partitions with fractional shares summing to at most 1/6 is covered when the contrast ceiling is positive for every allowed solid. General products inside a partition, a composition-dependent local field, correlated reference sampling and negative excess counts require new arguments.

For a candidate solid composition y set dₖ(x,y) = Σ kᵢyᵢ/xᵢ − n. The change in the solid precipitation drive at a feed is

    −(RT/s) F,       F = ln Z + Σ pₖ wₖ dₖ / Z.

This derivative includes the normalization of compositions. Using the molar correction alone misses the second term.

## Single-feed bounds

At fixed Z the largest numerator uses the largest d first. The smallest uses the smallest d first. Along each segment the function is ln Z + a + b/Z, so the only possible interior extremum at Z = b is a minimum. Sorting and evaluating these points supplies exact extrema in real arithmetic. shell_limits.py uses floating point as a screen. At the hot endpoint a single positive solid drive suffices to exclude. At the cold endpoint use a separate upper bound for each chemical potential and maximize the resulting solid drives. These component-wise extrema need not be simultaneously attainable. [All screens](results/shell_limits.csv) retain failures and inconclusive cases.

For ID 524, take Study 38 with its overlap removed and retain the other terms. At 904.15 K the active solid has a +1881 J/mol drive. A twelve-site replacement with the original cap of 2.492 can reduce that drive by at most 1189 J/mol, leaving 692 J/mol. It would take a cap of at least 5.20. Starting from just the Study 38 pair extrapolation, that floor becomes 5.55. For ID 751, even adding a twelve-site term at the inherited cap to all of Study 38 leaves the maximum possible drive below −1189 J/mol at 937.67 K. Relaxing the cap to six removes both individual exclusions.

## The paired constraint survives a much larger cap

Consider ID 15, called A, at 0.24/0.21/0.55 and ID 751, called B, at approximately 0.2530/0.2065/0.5405 NaF/KF/CsF. Suppose both are equilibrium last-melting points and the homogeneous liquid persists on heating. At U = 861.2 K every available solid drive at A must be nonpositive. At T = 937.6715686 K at least one drive at B must be positive. For that solid y and original drives D, require

    F(A,U) − F(B,T) > s[D(A,U)/(RU) − D(B,T)/(RT)].

Both sides are affine in y. Within the adopted solid solutions the ideal entropies cancel. All solid options are covered by pure NaF, KF and CsF plus the 5% NaF and 25% KF solubility caps of (Na,K)F and (K,Cs)F. Requiring each solid to be available at both temperatures is important. New solid branches or changing composition ranges can invalidate the test.

Allow each population weight to change by a factor between h and 1/h, h = exp[−H |1/U−1/T|/R]. This is implied by a magnitude bound H on its van't Hoff enthalpy, including for a sum of levels with bounded enthalpies. It also allows any other function obeying just this ratio. The two weights live in a quadrilateral with vertices (0,0), (W,hW), (W,W), (hW,W). Zero on one feed implies zero on both.

### Certificate

Write αₖ = pₖ(A) wₖ(U), βₖ = pₖ(B) wₖ(T), q = Z_A/Z_B. For any c, the paired contrast is

    ln q + [ c(1−q) + Σ { αₖ(dAₖ+c) − q βₖ(dBₖ+c) } ] / Z_A.

This adds c(Z_A−qZ_B) = 0. Bracket q by extrema of Z_A−q Z_B, a sum of independent linear functions on quadrilaterals. In each ratio subinterval upper-bound ln q by its midpoint tangent L. To prove an upper bound M, multiply by positive Z_A. For both endpoints q, verify

    L(q)−M+c(1−q)
      + Σ max_vertices [αₖ (L(q)−M+c+dAₖ) − q βₖ(c+dBₖ)] < 0.

Convexity in q proves the same statement throughout. Only c and the proposed bound are searched, independently per subinterval and endpoint of the solid ranges. [The stored witnesses](results/shell_joint_proof.csv) can be checked without optimizing. check_compartment.py recomputes baseline chemical potentials from directional derivatives, pure fusion and solution energies, and enumerates the quadrilateral vertices with interval arithmetic. It checks the q ranges, their continuous coverage and both sides of the bound for all 136 baseline/scenario combinations. Inputs are the frozen physical constants. The table gives the minimum remaining separation over the five solid endpoints in J/mol after multiplying by RT/6 at B. Positive excludes, negative is inconclusive.

| Maximum n | W | H kJ/mol | Pair 38 | SP | 38 without overlap | 38 plus shell |
|---:|---:|---:|---:|---:|---:|---:|
|12|6|0|1257|1598|1306|1294|
|12|6|25|152|284|200|189|
|18|6|15|332|200|303|311|
|24|6|10|178|46|149|157|
|30|6|5|210|78|180|189|
|36|6|0|203|200|251|239|
|42|6|0|−70|−199|−96|−87|
|24|0.125|100|1126|1467|1174|1162|

[Verified margins](results/shell_joint_verified.csv) use each baseline independently. A failed exclusion is not evidence that a feasible model exists. Larger shells or weights can damage stability or fail independent points. No derivative or curvature restrictions on the added block were needed.

## Source sensitivity

[shell_box.py](shell_box.py) reruns the interval proof for Study 38 plus the extra block at W = 6 with the reported A composition fixed. It moves the high marker down by the vertical pixel allowance, covers the entire horizontal range and varies KF/CsF over [0.3815,0.3825]. The lower high temperature still requires a precipitate if the raw score is met. At n = 12 the exclusion survives ±4 pixels on each axis for H = 0 and 10 kJ/mol. At n = 24 with H = 0 it survives ±2 pixels. At n = 24 with H = 10 kJ/mol the one-pixel replay remains unresolved in 50 of 58 terminal subintervals. Counts of subintervals have no statistical interpretation. [The output](results/shell_box.csv) gives dimensionless margins on the multiplied inequality. The nominal threshold cannot be transferred to uncertain compositions wholesale. Batch uncertainty of A and the event identity remain outside this calculation.

**Decision.** Stop trying extra positive cluster counts of the excluded types as the sole repair for this pair. Test reference-state correlations, saturation or the identity of the upper transition. A more complex selector among the same count functions inside the above class inherits the same bound.
