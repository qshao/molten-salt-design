# A sharp absolute activity bound from stability and smoothness

[Theory implementation](absolute.py) · [All observations](../results/forecast/absolute.csv.gz) · [Threshold inversion](ceiling.py) · [Standalone interval checks](check_absolute.py) · [Cross-property test](THERMAL.md)

## Envelope theorem

At fixed pressure and T follow any line from a pure neutral component to a fixed composition of the opposite face. Let z be the total fraction of all other salts. In units RT write g for the mixing Gibbs function on this line, k for its excess curvature and I=1/[z(1−z)]. The remaining ideal mixing contribution along the face is affine in z. Consequently

    g″=I+k,     D(z)=−ln a_solvent=−g+zg′,     D′=zg″.

Take g(0)=0, finite excess curvature with Lipschitz constant L and a stable liquid extension over the line. At fixed T the different feed positions may be metastable relative to crystals. The analysis requires stability with respect to liquid demixing along the entire line. Because k≥−I,

    k(z) ≥ sup_t [−I(t)−L |z−t|] = −J_L(z).

The right side is itself L-Lipschitz and ≥−I. Since I is convex, J_L equals I on [a,1−a], with the two endpoint tangents continued outside. Here 1/a²−1/(1−a)²=L, 0<a≤1/2. Define

    B(z,L) = ∫₀ᶻ t [I(t)−J_L(t)] dt.

For z≤a this is −ln(1−z)−z²[I(a)+L(a−2z/3)]/2. Continue with a constant to 1−a and integrate the other tangent beyond. Thus **D≥B**. A binary liquid attaining equality at all z simultaneously is obtained by integrating k=−J_L twice with zero pure excess endpoints. It is weakly stable, flat in total curvature over the middle. For strict stability use a small convex mixture with ideal and take the limit. The formula is a sharp infimum in the strict class. There is no finite prediction of actual cluster size from this theorem.

For a curvature floor and ceiling relative to ideal, mI≤g″≤MI, 0≤m≤1≤M, write d=−ln(1−z). The same construction, now on each of the two remainders, gives

    m d + (1−m) B(z,L/(1−m)) ≤ D ≤ M d − (M−1) B(z,L/(M−1)).

Use the continuous limit at m=1 or M=1. At L=0 this gives the extreme allowable constant curvature ±4 times the respective deviation from ideal. At L→∞ it gives md≤D≤Md. The two endpoints of a binary use the **same** extremal liquid for each side of the inequality because J is symmetric. For three or more salts the separate rays give necessary pointwise bounds and need not admit simultaneous equality.

## Temperature screen

Every allowed solid composition has nonnegative formula fractions. Its precipitation drive is increasing in the liquid partial potentials. At Tobs−10 K evaluate all solid competitors at their **upper** permitted liquid potentials. If even the maximum is nonpositive this point cannot pass. At Tobs+10 evaluate the maximum at the **lower** potentials. If nonnegative it cannot pass under ordinary crossing. At the upper end testing a single pure crystal already suffices for an exclusion. Use the project phase set for each chemistry, ordinary last melting and the same unmoved standards. This tests a class at the two temperatures. It needs no thermal law beyond the ordinary equilibrium interpretation of these endpoints. Any unrecognized additional precipitate could invalidate a cold-side exclusion. A mislabeled crystallization arrest or incorrect invariant feed might invalidate either side.

[Screen](../results/forecast/absolute_scores.csv) of the unchanged 391 nominal records. Here L applies to the entire dimensionless excess along **each** vertex ray. The table counts excluded readings conditional on that common budget. The remaining records can still contradict each other. An unrestricted M avoids any upper-curvature assumption. The exact-center rows with tol=0 are limiting sign diagnostics.

| L | Excluded with m=0, M unrestricted | Excluded with m=0, M=2 | Excluded with m=.5, M=1.5 |
|---:|---:|---:|---:|
| 0 | 4 | 76 | 125 |
| 6 | 1 | 56 | 106 |
| 24 | 0 | 37 | 101 |
| 100 | 0 | 30 | 97 |
| 1000 | 0 | 27 | 92 |

For L=24, m=0, M=2 all 37 exclusions involve Li. The largest lower-potential drive at the hot limit is +2.003 kJ/mol at id 17. Its [event record](../../cycle1/results/event_map.csv) flags the original assignment for verification. For a more explicit comparison, id 14 (LiF–KF–CsF, .455/.30/.245 at 661.2 K, [Dixon et al., Table 7](https://doi.org/10.1016/j.molliq.2024.125056)) alone needs M>2.5075 at L=24 or >2.3546 even if L is unlimited. Crystal LiF suffices to prove this. These are required maxima somewhere along specified composition rays. The curvature at the measured feed need not itself be maximal.

### Conditional extremes

At L=24, record 52 requires m<.120530, record 17 requires M>2.9284, hence any **common** class must allow a spread above 24.29. The tests involve two different liquids at two different temperatures. This number has a different meaning from the [one-ternary lower bound](../theory/SIMPLEX.md). Asymmetry across salts could favor chemistry-specific functions. It could equally reflect differing quality of the data.

| Input and assumptions | Required m below at L=24 | Required M above at L=24 |
|---|---:|---:|
| 52, nominal | .120530 | — |
| 52, ±4 combined pixels | .70366 | — |
| 64, nominal | .43289 | — |
| 64, ±4 px, ±.005, 2 K extra, ±100 J/mol | .68860 | — |
| 17, nominal | — | 2.9284 |
| 17, ±.005, 2 K extra, ±100 J/mol | — | 2.7968 |
| 8, same stress | — | 2.6050 |

The [independent check](../results/forecast/absolute_checked.csv) bisects with rational endpoints and evaluates inequalities using 48-digit intervals. Inputs 52 and 64 are the [Lipkina replot](../solids/NA.md) at (329,115) and (517,176), using (p−236.5)/1865 for the CsF fraction and 1300−500(q−19.5)/1302 K. Pixel stress combines symbol and axis error. Pure NaF is the only project crystal with positive drive possible at the lower boundary. With m=0, 52 needs L>19.53823 nominally, L>2.08007 with four pixels, and loses the obstruction under the joint stress. The quoted decimal inequalities round outward. Nominal input 64 alone requires L>5.0115. The [numerical thresholds](../results/forecast/ceiling_scores.csv) use −1 for an already impossible m=0. In the interval table a zero bracket means there is no positive threshold of that type or even m=0 is impossible. A cap reported at 1 is uninformative beyond that value. No jointly sufficient class is inferred from the separate tests.

## Activity-only application

Interpret [the 913.15 K cell](EMF.md) as D≤(1.74+o)/(f q) and use only stability, the pure normalization and the ideal singularity. No heat, phase diagram or partial enthalpy is needed.

| Gain floor f | Offset o, mV | Assay ± | Required L above |
|---:|---:|---:|---:|
| 1 | 0 | 0 | 218.272 |
| .8 | .07 | 0 | 103.922 |
| .8 | .07 | .005 | 85.877 |
| .8 | .5 | .005 | 24.014 |
| .8 | 1 | .005 | No positive lower limit |

A steep composition change could in principle sustain a small activity loss, but here even the least restrictive stable curvature for a moderate L is too high. The [500 mathematical controls](../results/forecast/absolute_tests.csv) compare the three formula regions with direct integration and admissible random cubics. [Fixed-parent controls](../results/forecast/absolute_parent.csv) sample each of the five candidate simple binaries at six temperatures. Derivative budgets from 1601 points with a small numerical cushion contain the actual partials at a coarser grid. The largest sampled L on LiCl–KCl is about 3.81 for Study 38 and 4.02 for SP. Sampling is only a scale check.
