# Cycle 10 | Can a composition change overcome the thermal response?

[Plan](../cycles10-12-plan/PLAN.md) · [Derivation and code](response.py) · [Path results](results/paths.csv) · [Solid vertices](results/vertices.csv) · [Full phase maxima](results/equilibria.csv)

## A stronger necessary test

Use the plan's C and Q for each fixed trial crystal. To have both upper endpoints strictly within 10 K, some crystal must give C>Q. No common winning crystal at the two feeds is assumed. The NK and KC solutions in this fluoride set have linear substitution penalties and ideal entropy. For fixed solid composition w their ideal entropies cancel from Q. Both C and Q are affine in w. Thus only the pure N, K, C vertices and the two substitution caps (5% Na in KF and 25% K in CsF) need checking. We verified the corresponding drive with entropy restored against the archived optimizers. The collective K–Rb challenger does not change these Cs-bearing phases.

For the dimensionless liquid mixing Hessian on the composition tangent plane at U assume 0 ≤ H ≤ M diag(1/z). The bilinear bound for any positive operator A between 0 and M I is

    aᵀAb ≤ M (‖a‖ ‖b‖ + a·b)/2.

This follows by centering at M I/2 and bounding the operator norm. In ideal-metric coordinates take a=(w−z)/√z and b=(y−x)/√z along z=x+u(y−x). Integrate over u and apply Cauchy–Schwarz to the product of norms. With v=y−x and ℓ=log(y/x) elementwise,

    C ≤ RM F(w),  F=(√[(Σ wᵢ²ℓᵢ/vᵢ−1)(v·ℓ)] + w·ℓ)/2.

Use 1/xᵢ at zero displacement. The square root in w is proportional to a norm of the affine function (w−z)/√z in the path integral. F is convex, so RM F−Q attains its maximum at a vertex. This strengthens the pilot by retaining the sign of the displacement. Its applicability requires a stable homogeneous continuation along the path.

## Results

Of the 21 pairs of 15 and 749–754, 17 have nonoverlapping strict 10 K windows. Each archived model fails the necessary contrast at 15→750, 15→751 and 752→751. The other 14 remain open under this test. No event label changes. For 15→751 the smallest Q−C is 1.987 J/(mol K) for Study 38 and 2.043 for SP. Allowing the solution caps cannot rescue either. Even an arbitrary **temperature-proportional** shift of each fixed solid energy cancels in this contrast. At least one of the two scaled drives must change by more than 0.994 J/(mol K) for Study 38 if both shifts are bounded equally.

Keeping the respective trial transfer enthalpies, a stable corrected model needs M>5.324 for Study 38 or >6.244 for SP, up to rounding. Their largest sampled ratios on the path are 0.895 and 0.975. This is conditional on retaining Q. [Tolerance roots](results/threshold.csv) for the fixed response are 42.51 and 42.30 K. They are numerical crossings, with decreasing gaps on a 61-point grid. They do not prove a universal error floor.

[Geometric stress](results/uncertainty.csv) encloses the path factors by component ranges, using the largest componentwise Jeffreys divergence and bounding the affine log term and reciprocal integral separately. A four-pixel shift in both axes, ±0.0005 in the cut ratio, ±0.005 per component at 15 and a hypothetical lower transfer enthalpy of 20 kJ/mol require M>1.915, compared with >4.323 at nominal coordinates for that same assumption. This lower enthalpy is illustrative, not an experimental bound. [Sampled corners](results/sampled.csv) still give positive gaps for both controls. No uncertainty distribution is inferred. The two records share source lineage, one reportedly a eutectic and the other an upper mark on a replot. See [event map](../cycle1/results/event_map.csv).

[Independent tests](results/independent_events.csv) use the earlier onset calculations and newly recomputed last melting. Records 517 and 523 are only 1 K apart. Their target bands overlap and no ordered-gap test applies. The collective solid reduces Study 38 onset errors to −7.54 and −7.77 K, but at 523 the final error increases from +40.95 to +82.38 K. For 524, baseline first and last errors remain +5.83 and +60.12 K. It is still impossible for a common prediction to pass 108 and 120 at the printed feed even allowing reported widths. Event evidence remains essential.

## A discriminating observable

[Evaluate ratios](activities.py) · [All five vertices](results/activities.csv). At U=937.67 K, C/R is the log of a ratio of neutral-component activities, weighted geometrically by trial solid composition. For NaF alone the Study 38 ratio at y versus x is 1.0425. To pass with unchanged Q this would have to exceed 1.3239. The chemical potential contrast would need to increase by more than 1.863 kJ/mol. Conversely if the activity response is correct, the mean transfer enthalpy would need to fall below 3.65 kJ/mol from 24.63. SP requires a ratio above 1.3896 versus its 1.0523. These are alternative conditional tests for the NaF branch. First establish whether NaF actually persists as the last crystal. A ratio at U may involve a metastable liquid. If the only available activity data are at higher temperatures, use independently constrained partial enthalpies for continuation and propagate their uncertainty.
