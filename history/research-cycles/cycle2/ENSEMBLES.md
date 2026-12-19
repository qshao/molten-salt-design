# What could a symbolic ensemble actually repair?

**Main finding.** A system-dependent convex blend of the Gibbs functions explored here has too little range. Even allowing much more freedom than a compact equation, the nominal phase calculation still gives at least 73 failures across 20 chemistries. A composition-dependent selector retains more freedom, but even that fails for at least 12 entries because a feasible solid assemblage lies below every available liquid Gibbs energy. These are conditional numerical bounds. They assume the listed upper transitions are true final melting events and use the archived solids. They do not exclude new molecular terms.

## Construction

[Implementation](hull41.py) and [all endpoint tests](results/hull41.csv). For every feed and temperature, form every corner of the following enlarged library.

1. Each binary contributes either its Study 38 Gibbs extrapolation or the SP counterpart. Allow every combination independently. For m cations this gives 2^(m(m−1)/2) choices.
2. Add any subset of the original four multicomponent residuals or one of the 26 neighborhood and control residuals or any of the 16 attribution residuals. The new residual is the complete corresponding law minus the Study 38 pair extrapolation. This gives 58 entries including duplicates. Binary residuals vanish.
3. Consider the convex hull of the resulting scalar Gibbs functions. There are 464 ternary vertices before removing duplicates. The construction includes independent pair interpolation and any subset weighting between zero and one of the four original residuals. Some individual combinations are unphysical or over budget. Retaining them makes the exclusion more demanding.

At a given temperature let the weights be nonnegative, sum to one, and have zero composition derivative. They may depend on ion descriptors, chemistry or temperature. For a solid of composition y the drive D = y·μ − g_s(y) is affine in the weights. Its maximum over allowed solids is convex. At a cold test T_obs−B a strictly negative maximum at every vertex excludes a precipitate for every blend. At a hot test T_obs+B, one admissible y giving a strictly positive drive at every vertex excludes every blend. The hot test searches witnesses at selected vertices and their means, then checks the chosen witness across **all** vertices. Failure to find a witness is inconclusive.

These tests assume ordinary single-liquid melting with no reentrant interval or intervening liquid split. They relax correlations between different feeds entirely. Even the same binary may be chosen differently in the larger systems. Actual smooth transferable equations are more constrained. Tolerances are numerical, 0.0001 J/mol on precipitation, with the existing solid branch solver. No randomized optimizer or parameter fit enters the test.

| Panel | K/Rb solid | Minimum failures at 10 K | Failed systems at least | Point RMS floor K | Equal-system floor K | Worst floor K |
|---|---|---:|---:|---:|---:|---:|
| Original 391 | Regular |73|20|7.26|11.54|55|
| Original 391 | Collective |75|20|7.84|13.44|60|
| Original 391 | Either per point |73|20|7.26|11.54|55|
| Numerical 29 | Either |9|3|9.65|10.65|20|

[Floor calculations](results/hull_bounds.csv) take the largest successful B per row and assign zero to every unresolved row. Rounded figures summarize the unrounded bounds. The two panels overlap and cannot be added. The 73 consist of 54 binary and 19 ternary points. The 9 are 105, 109, 119, 120, 664, 665, 666, D17 and D18. At 1030.6 K even the most favorable vertex for D18 has maximum drive −409 J/mol. At 949.15 K for ID 524 a K/Rb solid remains favorable by over 108 J/mol at every vertex, although the reported minimum was at 894.15 K. This interpretation of ID 524 is conditional on [event provenance](ARCHIVE.md).

## Can a composition-dependent neural selector escape?

Write the liquid g(x) = Σ wⱼ(x)gⱼ(x). The directional contribution to y·μ from weight derivatives is Σ gⱼ D_{y−x}wⱼ. Omitting this term violates the assumed scalar construction. Its magnitude is at most the span of vertex energies times half the sum of absolute weight derivatives, because those derivatives sum to zero. Normalize direction by d = ‖y−x‖₁/2. For cold tests use d ≤ 1−min(x). A margin M therefore requires total variation of weights per unit composition variation of at least M/(d span). For a softmax with logits l the derivative is wⱼ(Dlⱼ−mean Dl). The mean absolute deviation of a bounded variable is at most half its range. The required range of directional logit slopes is at least four times that sensitivity.

[Computed sensitivities](results/selector41.csv) use the full span or, under fixed pair selection, the smaller residual span. The latter assumes the chosen binary contribution has no composition-dependent selection, with the binary function itself still differentiated. At D18 with fixed pair choice the required logit slope range is ≥7.65, at 751 ≥11.72 and at 524 ≥20.86 (rounded). These are necessary, insufficient tests.

A stronger test comes from Euler homogeneity. Any composition-dependent normalized blend still has x·μ = g(x) ≥ min gⱼ(x). For last melting by T_obs+10, g(x) must be no larger than **any** solid assemblage at x. Thus if an all-solid mixture is cheaper than the minimum vertex energy, even arbitrarily fast switching fails. This argument also covers nonsmooth blends of values. It assumes a single homogeneous liquid above the transition. It need not apply to a partition with additional configurational entropy.

[All-solid witnesses](results/selector_dry.csv) from [selector41.py](selector41.py) use the primal mixture returned by the archived supporting plane solver. Adjacent points on a solid curve represent its numerical approximation. At ID 524 an explicit witness at 904.15 K uses 21% NaF and 79% K/Rb solid with K fraction 5/79. Even the cheapest liquid is above it by 129.70 J/mol (regular) or 158.73 J/mol (collective). The obstruction persists at +14 K. At 508 and 8 it persists at +20 K. Twelve original points fail at +10 K with regular solids or with either solid chosen separately. The collective model also fails at 457. Some margins are very small compared with plausible diagram error. No point on the separate numerical panel is excluded by this all-solid test alone.

**Implication.** The next mechanism must be capable of changing the Gibbs value outside the existing range or challenge an assumed phase or event. Simple voting, switching and a larger set of descriptor weights on these same vertices cannot accomplish that. These bounds concern Gibbs ensembles. A direct regression on temperature would bypass thermodynamic consistency.

[Direct replay](dry41.py) constructs specific all-solid states without the supporting-plane solver. The K/Rb and Cs/Rb mixtures use exactly the bulk fractions in the solid phase, reserving all Na as pure NaF at 524. At 515 use a NaF solid containing 3.7 mol% LiF, then LiRbF₂ and the remaining RbF. The chloride compounds mix with pure LiCl. [All 45 positive tests](results/dry41.csv) survive with these explicit phase amounts and compositions. The solids in these calculations are permitted competitors. Their use does not establish their occurrence experimentally.
