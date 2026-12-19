# Conditional phase predictions and thermodynamic checks

[Protocol and dated sequence of ideas](PLAN.md) · [Primary log](../LOG.md) · [Output tables](../results/forecast)

## What the tests know

Five candidate simple eutectics give 101 interior target records, 10 LiF–KF, 32 NaF–CsF, 35 LiCl–KCl, 6 NaCl–CsCl and 18 NaF–RbF. Of these 78 are benchmark readings, 14 are the later Basin series and 9 are Oak Ridge NaF–RbF additions. Invariant inputs of the earlier inversions are excluded. These cases test interpolation and information requirements. They have more information than either unconditioned baseline. Some of the historic measurements may have influenced an assessed parent.

- Same series removes the target feed and every exact duplicate, restricting training to the same source label. Gap removes feeds within .10 inclusive from that series. Source removes the source group including known shared families (Deadmore with SP ref. 49, and Oak Ridge labels together). Mixing series while removing all feeds within .005 is a separate stress.
- The local experiments use the nominal invariant **composition** only to assign an arm and use the appropriate pure endpoint. The full moment experiment hides both the composition and temperature of the invariant and all primary labels. Its trial L bounds the third derivative of the correction to each fixed parent. Test tolerances 2, 5 and 10 K are scenarios. Actual published widths are scored separately.
- All selections are based on training data or composition. The research sequence uses past outcomes to choose subsequent questions. These are retrospective checks. L is one specified sensitivity ceiling, never a per-target regression. The functions explored to bound possible behavior have many degrees of freedom. They are diagnostic, outside the ≤10-coefficient liquid model competition.

## A local rule with a sharp radius

The slope of a liquidus is constrained by transfer heat and liquid curvature, see e.g. [Malinovský](https://www.chempap.org/file_access.php?file=252a92.pdf#page=1). Let f be a common residual in G/(RT), with the parent supplying all temperature dependence. For a fixed solid composition s, its drive contribution is A_s=f+(s−x)f′ and A′_s=(s−x)k, k=f″. On one side of s write v=|x−s|. In the coordinate q=v²/2 the slope is exactly −k. At a measured contact, the residual drive is the negative of the parent drive.

Interpolate or extrapolate linearly in q between distances y,z. With |k′|≤L the absolute error in drive is at most

    L |(v−y)(v−z)(v+yz/(y+z))|/3.

To prove this, order the three distances. Each adjacent secant slope equals the negative mean of k on its interval with weight proportional to distance. Their difference is at most L times the difference of the two weighted mean distances since the intervals are ordered. Affine k attains this bound, so compute the ordinary interpolation error of v³/3 in q. The factorization above follows for any choice of target. Add each input drive uncertainty multiplied by the absolute interpolation weight. Invert a strictly decreasing total drive to return to K. This rule presumes that the actual solid is common to all three points.

[Nearest on each side](local.py), else two nearest on one side, frequently amplifies noise. On 100 same-series targets with supports, Study 38 residual interpolation gives 10.98 K RMS, 47.78 maximum, 77 passes, one locally unstable estimate. Ordinary linear T gives 9.42, 30.42 and 73. On 61 bracketed gap cases the SP residual improves 13.23/35.68 K for ordinary interpolation to 7.86/31.80. With another source only, Study 38 residual interpolation yields 19.12/50.32 over 85 available targets. All other rows and controls remain in [local_scores](../results/forecast/local_scores.csv).

[Minimum-radius selection](radius.py) uses every eligible pair, including a pure endpoint, and picks the smallest drive radius using training widths only. With 2 K input allowances, L=6 and Study 38 on Basin, the worst falls from 28.40 to 6.95 K, RMS 3.35 K. All 14 are below 10, eight within 2. Across the 100 same-series targets worst remains 47.76 K. Different pairs often give incompatible intervals. A good local answer can come from a globally inconsistent liquid assumption.

## Unknown primary and simultaneous information

Use the [exact moment cones](MOMENTS.md). Enumerate all splits compatible with the ordering of the training temperature intervals. For a sorted split assign the first n to the x=0 terminal. Require each assigned drive ≥0 at the cold edge and both ≤0 at the hot edge. These conditions are necessary for a stable, ordinary simple eutectic with monotone arms. Without all the stability conditions they are an outer relaxation. The target is known only by feed.

For a single convex feasible set of residuals, the maximum last-melting temperature is bounded above by taking the larger of the two separately maximized drive roots. At fixed T, the minimum possible maximum drive is the maximum over weights on the two pure drives of the minimum weighted drive. This is linear minimax with a compact weight simplex. Any such weighted lower test gives a valid lower bound, even if the iteration stops early. The weights have no interpretation as a newly fitted compound. Use decreasing drive roots with the search restricted to [400,1550] K. The outer temperatures are clipped at those endpoints. A nonmonotone hypothetical branch outside ordinary melting has no such guarantee. Take the union over splits, then the midpoint of its extreme temperatures as the minimax estimate in absolute error.

[15,003 split/scenario cases](../results/forecast/splits.csv.gz), 10,335 numerical exclusions and no unresolved cases. Necessary bounds use re-integrated dual kernels. [Individual targets](../results/forecast/unknown.csv.gz) · [Scores](../results/forecast/unknown_scores.csv). At L=24 and ±2 K:

| Training set and parent | Bounded / total | RMS / worst, K on bounded | Strict midpoint passes | Span <20 K | Intervals containing observed center |
|---|---:|---:|---:|---:|---:|
| Basin same, calorimetric | 14/14 | 3.21 / 5.81 | 14 | 12 | 8 |
| Basin same, Study 38 | 14/14 | 3.30 / 6.25 | 14 | 12 | 8 |
| Basin same, SP | 14/14 | 3.18 / 5.83 | 14 | 12 | 7 |
| Basin gap, Study 38 | 14/14 | 12.90 / 22.23 | 8 | 2 | 14 |
| Full same, Study 38 | 27/101 | 9.36 / 35.02 | 21 | 15 | 18 |
| Full gap, Study 38 | 30/101 | 15.73 / 35.02 | 17 | 8 | 25 |
| Full source, Study 38 | 0/101 | — | — | — | — |

For all three same-series Basin rows the predicted ranges overlap all held ±2 K intervals. The midpoint itself lies within ±2 K only 7, 6 and 6 times respectively. A span below 20 K controls error to a compatible **true** temperature. For a separate measured value with ±2 K uncertainty the corresponding full-span requirement is below 16 K. Whole-source withholding at this sensitivity leaves 16 missing and 85 inconsistent training problems. There is no transfer success. Examples include duplicated feed readings 147 and 158 with incompatible tight intervals. Near neighbors, source offsets and actual phase sequences matter more than the choice of parent here.

## Further implications and tests

1. [A solver-independent bound for the LiCl–KCl eutectic](BASIN.md) with a fixed thermal law and [the two-field extension](JOINT.md).
2. [Sensitivity to what the calorimeter reports](DROP.md) and [a thermodynamic inequality at different compositions](CYCLE.md).
3. [A later independent DSC onset and heat-capacity profile](INL.md) and [the equimolar LiF–KF control](KF.md).
4. [What an electrode and the terminal liquidus would require](EMF.md).
5. [Absolute stability limits across 391 records](ABSOLUTE.md) and [three independent activity checks](THERMAL.md).
6. [Neutral exchange predictions and a reference-free calorimetric design](DESIGN.md).

## Minimum measurement count

The [seven-input design and impossibility tests](EVERY.md) extend the analysis to a verified minimum at the realized observations, including assay uncertainty, an explicit stable decision curve, equal-input controls and cross-series failure.
