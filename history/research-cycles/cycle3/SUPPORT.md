# A stability test for arbitrary composition-dependent weighting

**Outcome.** Even with independently varying weights for each feed, 12 original records in six systems fail by the value constraint alone. A modest lower bound on the curvature rules out two more records in two more systems at nominal coordinates. One of the two is extremely sensitive to diagram reading. This pointwise screen excludes zero of the 29 numerical entries. It cannot establish that the remaining records can all be interpolated by a physical Gibbs function.

## Necessary conditions

Use the [cycle 2 library](../cycle2/ENSEMBLES.md), including every independent choice of Study 38 or SP binary extrapolation, every subset of four residuals and all the specified molecular alternatives. For a ternary there are 464 vertices with repeats. At a given T write L and U for the smallest and largest scalar liquid mixing Gibbs energies in the library, ideal part included. Any normalized nonnegative blend must be inside this range. A homogeneous, stable liquid of composition x has tangent μ relative to pure liquids. If the liquid Hessian relative to the ideal metric lies in [m,M] throughout each segment from x to z, then

    L(z) − M RT D(z‖x) ≤ z·μ(x) ≤ U(z) − m RT D(z‖x),
    L(x) ≤ x·μ(x) ≤ U(x).

Integrate the second derivative along the line. The ideal remainder is RT times the relative entropy D. For m = 0 only stability of the tangent against alternate liquids is needed. Omit the left inequality at infinite M. We make no assumption on the derivatives of the weights. Boundaries are limits from the interior. These inequalities allow slopes and values that are impossible for a common differentiable selection across all observations, which is conservative for exclusion.

[Computation](support42.py) uses pure, face, rational and transfer directions at multiple distances. At the cold endpoint maximize the largest allowed solid drive over the bounded polytope of possible slopes. Convexity of this maximum as a function of μ makes the corners sufficient. A strictly negative maximum means the liquid cannot crystallize even 10 K below the reading. At the hot endpoint minimize the maximum drive, adding exact trial solid compositions as linear constraints. Any positive lower bound means a solid must be favored 10 K above the reading. These tests require ordinary final melting without reentrance or a missing phase. Recorded minima remain conditionally interpreted.

[All tests](results/polytope.csv) use a 0.01 J/mol numerical threshold. The LP, finite probes and polytope intersection are screens. For all pairs free, m = 0 gives 12 hot exclusions, exactly the [direct solid witnesses](../cycle2/results/dry41.csv) for the usual K/Rb solid. With m = 0.2 the cold side adds 64 and 91. M = 4 gives the same counts. The alternate K/Rb solid is reported separately where applicable. Selecting one pair law throughout the multicomponent systems leaves fewer choices. For example, 675 is additionally excluded with the Study 38 pair restriction. The [batched implementation](value42.py) checks the values against the older derivative-based calculation at 396 feeds. No weights were optimized against temperatures.

## Independent check on the extra two exclusions

Two rays suffice. For z = (1−u)x+u eᵢ,

    μᵢ ≤ [U(z) − (1−u)L(x) − m RT D(z‖x)]/u.

The [interval calculation](witness42.py) evaluates the two parent equations separately at 42 decimal digits with archived constants. Use u = (.40,.10) for NaF–CsF and (.28,.046) for KF–CsF. Add pure fusion terms. For the K-bearing Cs solid allow the entire Henrian curve instead of the 25% cap. Maximizing over this larger set gives RT log[exp(D_Cs/RT) + exp((D_K−10448)/RT)] where the D values here are the pure drives. Mixed solid precipitation is excluded as well.

| Record | CsF fraction | Tobs−10, K | Maximum drive upper bound at m=.2, J/mol | More demanding temperature offset still excluded | Symmetric Cs fraction interval still excluded |
|---|---:|---:|---:|---:|---:|
| 64 | .150402 |1229.900|−70.84|2 K|±.0100|
| 91 | .100202 |1100.181|−1.71|.05 K|±.0001|

The [stress tests](results/rays.csv) take temperature offsets and composition intervals separately. An offset means testing at an additional fixed step below the cold endpoint. These are sensitivities and are not measured error bars. At record 91 even an extra 0.1 K defeats this particular witness. Neither cold exclusion should be counted as a new independent experimental discrepancy. The useful result is the general way to challenge a differentiable symbolic selector using only scalar bounds on its inputs. A new excess entropy from combining states can escape these bounds if its Gibbs value goes outside the interval.
