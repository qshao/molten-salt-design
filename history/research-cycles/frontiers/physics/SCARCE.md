# What can five mole percent of an added salt do?

## A finite bound for the ideal mixture of associates

Let X be an added salt or set of salts with total fraction z. The remaining salts define a face. Take p as the dimensionless partial mixing potentials of the full liquid. At the temperature of interest let every face liquid have

    g_face(y) − y·p ≥ φ > 0.

For [ideal mixtures of independent neutral groups](MIXED.md), associate weights P_N sum to one, and E[N]=x E[m] with m the total salt count in the group. On the face only groups with zero X remain. The contact inequality is equivalent to

    Σ_{no X} P_N exp(m φ) ≤ 1.

To see this, shift the retained potentials by a common scalar t until this sum is one. At the resulting face contact the mean fractions give y, whose tangent is p+t on the face. Convexity gives the contact gap t. Thus φ≤t. The inequality also follows directly from a trial distribution of associates on the face. Composition-independent internal energies, degeneracies and arbitrarily many microstates of the same counts are allowed.

Let Q be the probability that a group contains X, A the mean of m times the indicator of zero X, and b the minimum number of salt units in an X-free group. Subtracting the unshifted sum from the shifted one gives

    Q ≥ Σ_{no X} P_N [exp(m φ)−1] ≥ A [exp(b φ)−1]/b.

The second step uses convexity of the exponential with the chord anchored at zero. Let n be the largest number of salt units per formula unit of X in groups that contain X, i.e. max m/N_X. Then

    E[m] ≤ A + n E[N_X] ≤ E[N_X] [n + b/(exp(b φ)−1)].

Consequently

    n ≥ 1/z − b/(exp(b φ)−1).                                      (1)

In fact the same lower bound applies to E[m | X present] divided by E[N_X | X present]. A rare high-order state cannot resolve the conflict by itself. For a proposed cap n with nz<1, liquid stability requires

    φ ≤ log[1+b z/(1−n z)]/b.                                      (2)

All X-free group sizes are allowed even when their largest size exceeds n. Equal-size n gives the sharper ceiling −log(1−n z)/n. A stronger occupancy constraint follows when the gap is positive. The fraction of all formula units in X-bearing groups is at least 1−z b/(exp(b φ)−1). For free monomers and dimers this is already informative. These are conditions for an ideal mixture of groups as the full liquid. They do not apply to a correction added to another excess function or to an arbitrary interacting molecular theory.

## A temperature forecast from a binary first-melting threshold

For NaF–KF–RbF take X=KF. Adopt the archived crystalline options on the NaF–RbF edge, pure NaF and RbF. If every binary composition is dry at U then

    g_face(y,U) ≥ −Σ yᵢ dᵢ(U),    dᵢ=ΔG_fus,i/(RT).

At T<U the Gibbs–Helmholtz relation with integral mixing enthalpy ≥−B J/mol everywhere on this binary between T and U gives

    φ = minᵢ [dᵢ(T)−dᵢ(U)] − B (1/T−1/U)/R .                      (3)

Indeed the ternary must satisfy pᵢ≤−dᵢ(T) against each pure crystal to be all liquid, so (3) bounds every face gap from below. No binary composition or liquidus function appears. This uses the pure-crystal tie line as the **equilibrium dry face**. If there is significant binary solid substitution, an absolute dry-state offset bound is needed. The presence of extra phases solely in the ternary can only restrict liquid stability further. A single arbitrary liquidus point above T cannot be used for U. The dry bound needs the global minimum over the binary.

The fusion enthalpies exceed 20.8 kJ/mol from 670 to 959 K on the adopted standards by one-kelvin interval checks. Hence above all B tried here. The bound strengthens on cooling and with increasing U. Crossing (2) gives a lower forecast of the final-melting temperature with conventional persistence of the liquid on heating. Numerical bisection on a 0.01 K grid checks the last violating and first nonviolating hundredth by interval arithmetic. A weak bound outside the bracket is recorded as missing. [Implementation](scarce.py) and [forecasts](../results/scarce/forecasts.csv)

## Sources and initial implications

[ORNL-2548 §3.6 and §3.11](https://moltensalt.org/references/static/downloads/pdf/ORNL-2548.pdf#page=25) cites one Oak Ridge research program for both observations. It gives a preliminary binary eutectic at 675±10 °C and a ternary value of 621±10 °C at 21/5/74 mol%. [Source qualifications](../../cycle2/ARCHIVE.md). [Sangster and Pelton, p. 517](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=10) prefer Holm's binary at 667 °C (record 507), report an earlier alternative of 644 °C, and discuss small binary solid solubilities and the calorimetry represented by 375 x_Na x_Rb J/mol at 1008 °C. That single high-temperature representation gives no bound on the supercooled liquid. B, U and possible assay shifts are explicit sensitivities. The 10 K allowance on 507 and on the early alternative is the research tolerance. This does not supply a measurement uncertainty for either.

At T=904.15 K and B=5 kJ/mol use the lower binary temperature in each 10 K window. [Bounds](../results/scarce/bounds.csv)

| Assumed binary minimum at least | φ lower | Minimum m per K, as a conditional ratio | Excluded cap, arbitrary sizes | Excluded equal size |
|---|---:|---:|---:|---:|
| 938.15 K, Oak Ridge | 0.08602 | 8.868 | 8 | 14 |
| 930.15 K, Holm | 0.06630 | 5.412 | 5 | 8 |
| 907.15 K, earlier report | 0.00782 | no restriction | none | none |

For Oak Ridge at z=.05, at least 44.34% of the formula units would need to reside in K-bearing groups, with at most 5% K present in the feed. For z up to .055 the exclusion still reaches seven, with a conditional ratio above 7.05. A six-unit cap at z=.05 predicts final melting above 910.70 K, an eight-unit cap above 906.44 K. The equal-size exclusion at 14 has only 0.01 K of numerical separation at the reported precision and should not be interpreted as experimentally resolved. For Holm using the exact central temperature instead of the allowed lower limit increases the exclusion to nine. The weak result for the lowest historical temperature is a material limitation. The two-source contrast is retained throughout. This is a retrospective test and makes no claim about the actual size of a coordination shell.

## Interactions between associates

The ideal bound is sharp as a universal concentration inequality. Consider two salts A and X. Use pure A groups of size b, pure X groups of size n and one mixed group A_(n−1)X. Let the pure X fraction among X-bearing groups tend to zero and choose the mixed internal constant to realize that composition. In the limit Q=b z/[1−(n−b)z], p_A=log(1−Q)/b, so the exact face gap is (2). For n=b=1 use just the pure groups. This limiting family checks the mathematics and does not realize the given salt system.

Now use a dimensionless group Gibbs function Σ P log(P/a) + h(P) per group, with genuine nonideal interactions. Assume internal equilibrium with positive permitted populations. This includes composition dependence through the group fractions themselves. The trial group distribution S on the face normalizes the X-free subpopulation of P to one. Its mean size is A/(1−Q). By stationarity and extensivity, the trial Gibbs gap from the plane p, per group, equals

    KL(S‖P) + D_h(S,P) = −log(1−Q) + D_h(S,P),

where D_h subtracts the tangent at P. Since this trial cannot improve on the face minimum,

    φ max{b, Q (1/z−n)/(1−Q)} ≤ −log(1−Q) + D_h(S,P).               (4)

Here A≥(1/z−n)E[N_X]≥(1/z−n)Q as in (1). For an ideal mixture D_h=0 and the maximum of the resulting gap occurs at Q=b/(1/z−n+b). More generally if D_h≤κ KL on this projection, κ≥0, multiply (2) by 1+κ. A positive remainder is required when the ideal ceiling is exceeded. A concave correction cannot accomplish this. h may depend on temperature. No heat of group interactions is directly determined by (4).

For a regular attraction between X-bearing and X-free groups take h=−w Q(1−Q) with w≥0. Then D_h=w Q². This also covers any correction whose remainder is bounded by w Q². For this calculation require a cap n on **all** group sizes. Hence Q≤nz. Put r=1/z−n and q₀=b/(r+b). Below q₀ the right side of (4) divided by b increases. Above q₀ maximize

    F(q)/r = [−(1−q)log(1−q)/q + w q(1−q)] / r

over [q₀,nz]. This function is strictly concave from the series 1−Σ_{j≥1} q^j/[j(j+1)] for the first term. The tangent at any numerical trial point supplies an upper bound over the entire interval. At the reported minimum requirement we check the exclusion using interval arithmetic, then check a feasible q for the relaxed inequality one cent higher. This brackets the necessary coefficient. Feasibility for the salt system could require more.

For the Oak Ridge lower binary threshold, B=5 kJ/mol, z=.05 and T=904.15 K, minimum attractive coefficients W=RT w follow. [Interaction bounds](../results/scarce/interaction.csv) and [333 mathematical controls](../results/scarce/sharp.csv) from [interaction.py](interaction.py).

| Cap n | Minimum κ | W lower bound kJ/mol of groups | W lower with dry energy offset |
|---|---:|---:|---:|
| 1 | 0.677 | 104.44 | 74.21 |
| 2 | 0.591 | 50.13 | 35.02 |
| 4 | 0.418 | 22.73 | 15.17 |
| 6 | 0.246 | 13.32 | 8.00 |
| 8 | 0.074 | 6.53 | 0 |

The last column weakens the binary support at U by −log(.99) in units of RT. This is an assumed energy offset, motivated by the solvent chemical potential of an ideal solution with 1% solute. A one-percent solubility by itself does not prove this energy inequality for arbitrary solids. For n=6, w Q² at Q=.30 and W=13.32 kJ/mol shifts a group potential by only about 1.20 kJ/mol of groups. W is a coefficient in a hypothetical interaction function, distinct from a calorimetric observation or the missing energy per mole of salt. These bounds give necessary many-body scales under explicit assumptions, with no claim that the material organizes into these species.
