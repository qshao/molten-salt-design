# Cycle 8 | Edge conservation limits association

[Plan](PLAN.md) · [Implementation](edges.py) · [Full scores](results/scores.csv) · [Hot constraints](results/witness.csv) · [Sampled stability](results/stability.csv)

Let the unordered edge distribution be rᵢⱼ=(2−δᵢⱼ)xᵢxⱼ. A shell consists of three labeled draws. The additional weight of a motif with edge counts M is c times its multiplicity. Put q=r exp(l) elementwise, and form Z=(Σq)³+Σ cₘ∏qᵢ^Mₘᵢ. For the joined minor cations use 3×5 extra arrangements, for the separated case 6×1.25, or 3 and 6 simultaneously for the mixed case. The fractional factor represents statistical weight. At l=0 each produces the same extra 30 xᵢxⱼxₖ⁴ per triple and unit multiplicity.

Minimizing relative entropy minus the microscopic log weight, at each specified marginal r, gives the dimensionless increment max_l [3 r·l−log Z]. A free additive shift fixes Z=1. Solve ∇Z=3r, which simultaneously normalizes Z by homogeneity. Each edge then has the required marginal by permutation symmetry. On the simplex the gradient in r is 3l, with Hessian 9(∇²Z)⁻¹−3 diag(1/r). Include the derivative of r in both composition derivatives. This term adds entropy with zero extra H and Cp. It stays between the unconstrained negative log partition and zero. The shared-edge construction is an approximation on a tree. A half factor is a sensitivity to shell density. No calorimetric measurement fixes it. Marginal residuals were below 2×10⁻¹¹ on [the explicit checks](results/margins.csv). Early normalization and binary-limit checks caught an incorrect factor for unordered unlike edges. The corrected implementation uses 2xᵢxⱼ throughout.

## The Rb-rich conflict

Using V12 as the same diagnostic parent, record 524 gives the following results. The drive is the maximum at 904.15 K. Curvature is relative to ideal along the sampled Rb-rich cut, using the least eigenvalue of the tangent Hessian.

| Extra states | Error K | Drive J/mol | Lowest relative curvature |
|---|---:|---:|---:|
| No change | +60.91 | 1226 | 0.602 |
| Free 4 | +6.38 | −92 | −0.501 |
| Joined 4 | +69.70 | 1424 | 0.351 |
| Separated 4 | +29.58 | 486 | −0.089 |
| Both 4 | +32.70 | 562 | −0.130 |
| Separated 1 | +46.95 | 902 | 0.354 |
| Separated 4 at half density | +42.99 | 808 | 0.257 |

Joined motifs need a scarce Na–K edge. Separated motifs use two Rb-bearing edges and retain more of the response. At equal multiplicity the ordering of the two geometries matters. No combination tested both passes this event and preserves the one-liquid hypothesis. Even joined 4 shows instability elsewhere in the broad sample. The certificate is a necessary inequality evaluated on each law, not an extra fitted term.

## Transfer

On the compact core the best peak among the tested edge models is 101.25 K for joined 1. This produces 29 new severe misses and 34/45 resolved slopes. On V12 the joined 1 case gives 106.40 K peak. All [grouped comparisons](results/held.csv) with the historical control keep that control. The V12 and half-density variants are diagnostic. Curve predictions with loss of curvature are metastable calculations only. Shared edges provide a constraint, with no evidence here for a universal extra association weight.
