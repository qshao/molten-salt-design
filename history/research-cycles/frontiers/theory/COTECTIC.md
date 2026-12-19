# A test from a middle thermal arrest

## Question and answer

The [alternative 843 K contact](INVARIANTS.md) admits all 19 upper temperatures in a much gentler curvature class. Can its **phase sequence** also explain the three thermal bands in Fig. 10c? The most informative composition has nominal (NaF,KF,CsF)=(.42,.22804,.35196), and a middle marker at 882.26 K. Its ratio v=K/(K+Cs)=.39317 nearly equals .39487 at the alternative contact. They are from different source families.

**Finding.** Under the assumptions below the equilibrium on that cut contains liquid plus pure solid NaF throughout the middle marker's entire window, even allowing the specified assay, temperature and digitization stresses. No change in phase assemblage occurs there. The two observations used as inputs are ref. 57's eutectic and ref. 57's upper marker 756 on 10b. The challenged symbol is from ref. 56. No upper marker from 10c or exact composition from ref. 56 is needed. This is a retrospective conditional cross-source test of a class. A solid phase change, an incorrect phase set, a different partial enthalpy, sharper compositional response, an alternative assay, an unresolved non-equilibrium arrest, or misreading the plot could all change its interpretation.

| Condition | Consequence under the Study 38 thermal change |
|---|---|
| Nominal 843 K contact and nominal middle composition | A second crystal can only appear at or below 844.59 K |
| Allow ±10 K at that invariant | At or below 854.63 K |
| Also ±.005 per invariant mole fraction and ±2 px at the middle symbol | At or below 867.65 K |
| Also ±2 px on the frame calibration and 843.15 K alternative | Below 868.98 K by the stronger finite test |
| Require final melting at 756 within its window | Final melting of the middle feed must exceed 957 K |

The stressed middle symbol reads 878.99045–885.53889 K. With the 10 K tolerance its allowed interval lies wholly above 868.98 K and below 895.54 K. The first three rows use a derivative bound. The fourth and fifth use a separate finite comparison. Reporting more than one decimal in a certificate specifies a numerical separation and implies no such precision of the measurement.

## Readings, labels and validation

Extract with `pdfimages -f 19 -l 19 -j manuscript.pdf figure` from the [accepted manuscript](https://www.osti.gov/servlets/purl/3028744#page=19) identified in [INVARIANTS.md](INVARIANTS.md). The 1263×1142 JPEG has SHA256 1334cbd6ca3266e63bace23d4438c4da6cc6412bb7cefbc4c341c1f37c6426d1. Use the [archived axes](../../../mathematical-thermodynamics/overlap36/inputs/iso_axes.csv), pixel centers from top left. [22 additional readings](low_markers.csv) come from manual inspection and a circle-center cross-check. The panel 10c horizontal scale runs from 0 to .5 CsF over 141.5–562 px. The vertical ticks are 1100 and 800 K at 687 and 1053.5 px. The challenged marker is centered near (437.5,953), local index j=14 in [the combined table](../results/low_symbols.csv). This is separate from benchmark ID 14. The low band at the same horizontal coordinate is about 849.93 K and an upper marker at (438.5,781) is about 1023.06 K. The interpretations used for testing are first melting for the lowest group and onset of the second solid on cooling for the middle group. The figure does not establish those identifications. Two symbols overlap labels, and the lower of a close pair remains unresolved. Exclude frame endpoints. Keep these conditional readings separate from the 391 and 29 rows. The same-source plots cannot provide prospective validation.

Allow independent two-pixel deviations in each center and each tick defining the scale. The fixed 0.42 cut stays fixed. Vary the three components of the 843 K liquid by up to .005 each on the simplex, which gives c=K/(K+Cs) in [.303/.78,.313/.78]. Normalize v from the stressed 10c scale. The resulting range .3849686–.4013695 and c lie in [.384,.403]. Allow the entire [833,853.15] K at the invariant. Use [.65245,.65255] for 10b's KF/CsF and the same two-pixel convention for its upper marker. These are stress choices. No experimental widths are known.

[Direct baseline checks](../results/low_predictions.csv) use the pure standards and capped solution phases of the [validation project](../../validation/METHOD.md). At a low event, with all solids present the plane is the one in INVARIANTS.md. If v is below its Cs-rich solubility b, the K-rich phase is unavailable by mass balance. Then use residual solid potentials (0,log v+10448/RT,log(1−v)) and solve for the supporting liquid. For a middle event on cooling, NaF leaves v fixed in the liquid. Solve its saturation equation until a second phase has zero drive. The numerical roots are comparison diagnostics. Study 38 gives 842.97 K and SP 836.91 K for the middle symbol. The phase added is Cs-rich for Study 38 and K-rich for SP. This difference is a useful warning about inferring phases from temperatures.

## Assumptions

Fixed pressure. One smooth liquid Gibbs energy stable over the simplex, no extra solid or liquid phases, usual equilibrium common-tangent rule. Measured phases are unrestricted among the allowed solids. Treat each solubility limit as a hard cap, include the pure endpoint, and keep the solid substitution penalties 24770 and 10448 J/mol. Let r be the liquid partial potentials relative to pure crystals divided by RT. Write n=x_Na, v=x_K/(1−n). Use θ=−1/(RT), increasing on heating. Write hᵢ=−∂rᵢ/∂θ, the pure fusion enthalpy plus the liquid partial mixing enthalpy. For crystal w with penalty H_w (including its solute fraction) its drive is w·r minus the dimensionless substitution and ideal mixing cost. Its θ derivative at fixed liquid composition is −w·h+H_w. Positive drive means precipitation lowers the Gibbs energy.

Use m₀=.30 and M₀=1.60 times ideal Hessian at U=937.671568627451 K and a composition-only dimensionless correction to Study 38. [Interval thermal changes](../results/cotectic_thermal.csv) give m=.265 up to 900 K, m=.26 from 900 to 1050 K, M=1.675 throughout 830–1050 K. At [868.98 K](../results/section_thermal.csv) use m=.283, M=1.641. The proof also works separately with enthalpy bounds and a uniform Hessian envelope, described below. The argument only needs smoothness in the region of the path and the stated convex remainders for the finite comparison. For the nonsmooth Hessian limit of a smooth sequence with arbitrarily small slack use the strict margins or the smoothing argument of [SIMPLEX.md](SIMPLEX.md).

## Derivative along NaF saturation

Use the tangent basis ∂x/∂n=(1,−v,v−1) and ∂x/∂v=(0,1−n,n−1). The entropy metric is diagonal, with entries 1/[n(1−n)] and (1−n)/V, V=v(1−v). Write the liquid Hessian in the corresponding orthonormal basis as [[a,b],[b,d]], with eigenvalues in [m,M]. Put s=d−b²/a, t=b/a, μ=(M+m)/2, D=(M−m)/2. Schur complements of the two semidefinite inequalities give

    (s−μ)² + m M t² ≤ D².

Indeed s≥m+a m t²/(a−m) and s≤M−a M t²/(M−a), using continuity at equality. Eliminate a, or maximize the smaller allowable t² at a=mM/s. In particular |t|≤ρ=D/√(mM). These bounds constrain the joint variation in tilt and reduced curvature. Assuming that their maxima occur together gives a looser result.

On r_N=0, the Gibbs–Duhem differential gives

    dn = n h_N dθ/a − (1−n)√(n/V) t dv.
    d drive_w = τ s dv/V − [A−τ h_N √(n/V) t/(1−n)] dθ,
    τ=w_K−(1−w_N)v,    A=w·h−H_w−h_N(w_N−n)/(1−n).

For each pure or capped endpoint impose A>ρ J where J=|τ| h_N √(n/V)/(1−n). This is sufficient for every intermediate composition in that family by linearity before taking the absolute value. The [interval slabs](../results/cotectic_slab.csv) check 0≤n≤.43, .384≤v≤.403, 830–1050 K, including positive h_N. The smallest lower margin exceeds 2136 J/mol. Consequently every competing drive **decreases** with temperature on this saturation surface at fixed v. Also ∂r_N/∂n=a/n>0. A change of maximizing solid composition at a cap does not invalidate the inequalities for its fixed trials.

For a move of v with the same sign as τ, the drive cannot increase if θ rises by at least β times the absolute change of v, where

    β = |τ|/V (μ A + D √(A²+J²))/(A²−ρ² J²).

This follows by maximizing s/(A−Jt) over the ellipse. Use the positive root of (β A/q−μ)²=D²[1+(β J/q)²/(mM)], q=|τ|/V. The adverse signs are reversed for decreasing v. Start on the invariant and follow this artificial test path, using an upper bound on β common to the two endpoint trials with the adverse sign. Opposite signs can only decrease their drives. A bound on √n follows by integrating its differential inequality, giving

    n_end ≤ [√n_start+ρ |Δv|/(2√V_min)]² exp(h_N,max β |Δv|/m).

If this is below the slab cap, the whole path stays in the box by a first-exit argument. The lower boundary n=0 is excluded because r_N→−∞ there by the positive curvature floor, with the other coordinates in a compact interior interval. Along this constructed path r_N=0 always has a continuation since ∂r_N/∂n>0. Once above the endpoint, all competing drives decrease on heating. [Bounds](../results/cotectic_bounds.csv) record the weaker results as well. With the full frame stress this derivative estimate loses the separation. A different finite test recovers it.

## A finite exclusion at a temperature between the two observations

At T=868.98 K compare the invariant composition X=(x,(1−x)c,(1−x)(1−c)) to any NaF-saturated liquid Y=(y,(1−y)v,(1−y)(1−v)). Compute the thermal loss l=r(X,T_e)−r(X,T) by canceling entropy terms. At X the three losses are positive. Put H=l_N. The difference r_N(Y,T)−r_N(X,T)=H is known even though y is unknown. Use the two exponential inequalities from SIMPLEX.md with C=M−m and vector

    Δ=[r(Y,T)−r(X,T)−m log(Y/X)]/C.
    X·exp(Δ)≤1,    Y·exp(−Δ)≤1.

Set A=Δ_N and B=log(y/x)−A so that MA+mB=H. NaF consumes x exp(A) and x exp(B) of the two budgets. Normalize the remaining K,Cs coordinates by setting Zᵢ=Xᵢ exp(Δᵢ)/(1−x exp(A)). The remaining inequalities become

    ΣZᵢ ≤ 1,    Σ cᵢ vᵢ/Zᵢ ≤ 1+L,
    L = x (exp A−1)(exp B−1)/[(1−x)(1−y)],

where cᵢ and vᵢ denote the two conditional compositions. If A or B is negative use 0 as an upper bound for L. Otherwise cover A=f H/M and B=(1−f)H/m for f in [0,1]. Use (exp A−1)(exp B−1)≤AB(1+exp(A+B))/2 by convexity of the exponential integrated over the unit square. The code uses ten cells in f.

For one retained component with conditional fractions c,v write Z=c u. Eliminating the other component yields

    (1+L)c u²−(c+v+L)u+v ≤ 0.

The larger root increases with L. At L≥0 it lies at or above 1 by substitution. It decreases with c and increases with v by implicit differentiation. The shift common to the retained species is bounded using log concavity in A and B,

    m log[(1−y)/(1−x)] + C log[(1−x exp A)/(1−x)] ≤ −x H/(1−x).

This follows by applying the tangent at zero to log(1−x exp t) at t=A+B and t=A. Hence rᵢ(Y,T)≤rᵢ(X,T)−xH/(1−x)+m log(vᵢ/cᵢ)+C log uᵢ. The [280 interval cases](../results/section_slack.csv) check each bound and exclude saturation of **both** solution solids even allowing their uncapped maxima. For the K-rich phase the residual is r_K−log(1−exp(−24770/RT)), with the same sign as the optimized drive. For the Cs-rich phase use log[exp(r_Cs)+exp(r_K−10448/RT)]. A separate [reverse support calculation](../results/section_N.csv) proves positive NaF drive at bulk n=.42. Thus the unique NaF-saturated liquid at this temperature has 0<y<.42, and the mass-balanced liquid amount is .58/(1−y). Its tangent supports both the liquid and all solids.

On heating from this state, the saturated liquid's n increases, all other trial drives decrease, and a terminal boundary is possible only when n reaches .42. Thereafter all fixed-composition drives decrease at the feed, so no re-entry is possible in the tested interval. The middle event therefore cannot be a second-phase onset. This part uses no upper symbols.

## Could the mark be final melting instead?

Use [marker 756](../results/last.csv) with the same conventions. Its uncertainty-adjusted lower edge exceeds 1009.87 K. At least one trial crystal must have positive drive there at 1009 K. If no crystal survived at the target feed at 957 K, the two-feed bound from SIMPLEX.md applied to the same trial would make its drive negative at 756. The program uses upper pure supports and endpoint interpolation, encloses the Hellinger distance by its maximum on vertex pairs, and checks positive transfer enthalpies. The smallest contradiction exceeds .00367 in RT units. Thus the NaF-plus-liquid region persists across the complete tested middle window. The input markers belong to ref. 57. No assumption about the 56 temperature or composition beyond the cut and middle pixel enters the prediction.

## Without the Study 38 liquid

Alternatively assume curvature .3–1.6 at **all relevant temperatures**, and |partial Hmix|≤B at X along the comparison path, throughout the saturation strip, and at the two target feeds for the terminal test. The assumptions are distinct from a single-temperature curvature bound. [Derivative signs](../results/section_heat_signs.csv) use the pure fusion equations with ±4.5 kJ/mol added to each component independently. [Finite tests](../results/section_heat.csv) divide the eutectic window into 0.1 K intervals and choose a test temperature above each interval's lower edge. This allows the thermal correction to use the smallest necessary temperature difference. The final melting bound exceeds 930 K.

| Invariant assay allowance | Center shift, px | Axis shift, px | Assumed B, kJ/mol | Upper test T, K | Result |
|---:|---:|---:|---:|---:|---|
| 0 | 0 | 0 | 4.5 | 865.1 | Excludes middle |
| .005 | 0 | 0 | 3.5 | 871.1 | Excludes middle |
| .005 | 2 | 0 | 1.5 | 869.9 | Excludes middle |
| 0 | 2 | 2 | 2.2 | 868.9 | Excludes middle |
| .0025 | 2 | 2 | .75 | 868.9 | Excludes middle |
| .005 | 2 | 2 | 0 | 868.9 | Inconclusive |

A failed bound does not establish feasibility. Partial enthalpy limits have not been measured and need not hold in the reference liquid. All alternatives keep the solid set and pure standards fixed. The stress on a pixel is separate from a physical uncertainty on the actual bulk NaF mole fraction. The latter remains unresolved.
