# Independent review of phase equilibrium and the proposed liquid corrections

AI scientific review · 17 December 2026 · [Research plan](../RESEARCH_PLAN.md)

**Recommendation.** Continue the phase-equilibrium study. Freeze the Study 38 liquid for comparison. Stop the proposed two-direction repair of LiF–KF–RbF with the existing binary parent and solids. Both its coefficients cancel from a necessary inequality. More importantly, an apparent success on both upper temperatures can conceal a large error at first melting.

## Evidence and interpretation

I recomputed the [391-row comparison](../records.csv) and obtained 15.162 K RMS with 245 passes, 51 high predictions already forced by pure solids, 28 other high predictions and 67 low predictions. [Study 37](../../mathematical-thermodynamics/liquidus37/README.md) recovered useful reaction information. [Study 38](../../mathematical-thermodynamics/exchange38/README.md) improved retrospective errors. [Study 39](../../mathematical-thermodynamics/solids39/README.md) demonstrated the danger of optimizing a single thermal event. Keep the worst-case criterion, the separate comparison to reported widths and the separate reaction score.

The [19-row baseline decomposition](../diagnosis.csv) sums correctly. The exchange contribution leads on 15 rows. Algebraically it equals maxⱼ (yⱼ−b)·Δμ. It can be first order in displacement, while the bulk divergence is second order. Even an ideal liquid can therefore look exchange-dominated. As a control at each fixed geometry substitute Δμᵢ = RT ln(bᵢ/xᵢ) and compare the **individual** projections before taking a maximum. Report which solid wins and how the answer changes for degenerate solid assemblages. Keep the measured residual and interval width separate from these model diagnostics.

The following checks use [Study 39 equilibrium functions](../../mathematical-thermodynamics/solids39/equilibrium.py), independently evaluated trial compositions and the inherited standards. All energies are J/mol of salt formula units. Cancellations are exact at the nominal fractions. Thermodynamic numbers use floating-point arithmetic. No liquid coefficient was fitted.

## 1. Test the products before changing the liquid

The [source ledger](../../mathematical-thermodynamics/overlap36/sources.md) treats ORNL ID 523 as preliminary. ID 517 comes through a compilation. Retain both as stress cases pending the original event assignments. The tests below use Li/K/Rb order.

Extend the [Study 36 product test](../../mathematical-thermodynamics/overlap36/theory.md#why-the-two-rb-assignments-depend-on-the-solid-model) to the two-contact solid. At 523, suppose LiF, LiRbF₂ and (K,Rb)F are the three eutectic products. All KF must enter the mixed crystal, whose Rb fraction v must satisfy v ≤ 0.275/0.600 = 11/24 for nonnegative reaction amounts. Let g be its mixing Gibbs energy relative to pure solids. Then μᴿᵇ = g+(1−v)g′ increases with v by convexity. Evaluating at 11/24 gives upper bounds throughout 703.15–723.15 K, since both trial expressions decrease with T there.

| Quantity | Bound, J/mol |
|---|---:|
| RbF potential required by LiF and LiRbF₂ | ≥ −761.91 |
| Maximum permitted by original mixed crystal | ≤ −3827.54 |
| Maximum permitted by two-contact crystal | ≤ −5617.59 |

**This particular three-solid eutectic is excluded for any liquid law under either solid model.** A two-solid trough, a different reaction or changed solid energetics remain live hypotheses. Require the phase count, common supporting plane, liquid composition and signed reaction amounts even if both temperatures pass. The [Study 38 sodium proof](../../mathematical-thermodynamics/exchange38/solid_bound.md) concerns a distinct product set.

## 2. Two upper temperatures exclude both exchange directions

Let A denote 523 at (0.40,0.325,0.275), 713.15 K, and B denote 517 at (0.50,0.24,0.26), 714.15 K. Write h=6LKR, f=h(R−K) and g=h(L−K−R), where L, K and R here denote mole fractions. For quartic p, uᵢ(p)=∂ᵢp−3p. I reproduced the [single-direction witness](../witness.csv) at A, obtaining +725.78 and +1988.66 J/mol at 723.15 K.

For the two-direction test take the **same T** at both feeds. Choose v=10461/20120, λ=2475/2012 and y=(0,1−v,v). For p=f and p=g separately,

    y·u_A(p) + λ u_B,Li(p) = 0.

The relevant pairs (u(f),u(g)) are (−0.215325,−0.2178) for A,K, (0.207675,−0.2418) for A,Rb and (−0.003744,0.1872) for B,Li. Consequently the drive of y at A plus λ times the pure LiF drive at B is independent of **both** coefficients even if each varies arbitrarily with T. At 724.15 K, the later of the two upper thresholds, the sums are

| Solid | A trial drive | B LiF drive | Weighted sum | Zero of sum, K |
|---|---:|---:|---:|---:|
| Original | 693.385 | −67.552 | **610.287** | 735.716 |
| Two contacts | 1949.715 | −67.552 | **1866.618** | 757.084 |

If both observations are final melting temperatures and homogeneous liquid persists above each crossing, both drives must be nonpositive. At least one fails. Positive sums up to the zero imply paired worst errors of at least 21.56 and 42.93 K, respectively. Additional solid competitors cannot remove these two trial states. Changing a binary parent, the specified solid energies, an event assignment or a composition can change the conclusion.

As a sensitivity check, independently keep each feed fixed or transfer 0.005 mole fraction from any component to either other component. Recompute v and λ by the same two equations. All 49 combinations retain positive weights and sums, with minima 284.43 and 1538.85 J/mol. At 0.010 transfer the minimum original sum becomes −39.44. This discrete test gives neither an uncertainty distribution nor a proof throughout an assay interval.

## 3. Both endpoints constrain every quartic that preserves the binaries

Assume both melting intervals must lie inside the relaxed common window [703.15,724.15] K, with ordinary freezing, single homogeneous upper liquids and the existing phase list. This is a conditional stress test. At the lower T the minimum all-solid energy must be no higher than the feed liquid. At the upper T every trial solid drive must be nonpositive. These are necessary tests only.

To reproduce the lower rows, let dᵢ be the pure precipitation drives. Compute (1−L)gₛ(R/(1−L))−Σ xᵢdᵢ, where gₛ is the mixed-crystal energy relative to pure solids. LiF plus that crystal attains the minimum. Its supporting plane lies below LiRbF₂ since the Rb potential at both feeds lies below −508.06 J/mol at 703.15 K. For an upper mixed-crystal row use (1−v)dᴷ+v dᴿᵇ−gₛ(v). Use the Study 38 liquid for the constants.

| Required quantity ≤ 0 | Original | Two contacts | Coefficients multiplying energy scales of (f,g,h) | Weight |
|---|---:|---:|---|---:|
| B lower, solid minus liquid | 573.088 | −90.348 | (−.003744, 0, −.1872) | 935/1776 |
| B upper, pure LiF | −67.552 | −67.552 | (−.003744, .1872, 0) | 605/592 |
| A lower, solid minus liquid | 481.053 | −306.569 | (.010725, .0429, −.2145) | 4747/5291 |
| A upper, v=1/2 | 708.020 | 1968.352 | (−.003825, −.2298, .291) | 1 |

Every ternary polynomial of degree ≤4 vanishing on all three faces is LKR times an affine function on the simplex. Thus f,g,h span it. The positive weights annihilate all three columns exactly. Their sum against the constants is **+1372.29 or +1576.70 J/mol**. This excludes every T-independent correction in this class. Dividing each weight by its row temperature preserves the positive contradiction for purely entropic corrections.

For arbitrary T dependence the weighted sum changes by Σᵢ wᵢ[δgᵢ(724.15)−δgᵢ(703.15)] over the two lower rows. Hence the required weighted mean incremental liquid mixing entropy over this 21 K interval is at least **45.90 or 52.74 J/mol/K**, dividing by 21 times the sum of the lower weights. This is a demand on a proposed correction. It requires independent thermal evidence. Changes to the lower solid hull require recalculation.

**Control.** Add −RT ln(2) h to Study 38 as a hypothetical twofold multiplicity. Its Li potential increment vanishes at B. With original solids the computed upper crossings are 705.12 K at A and 721.28 K at B. Both pass. Yet the liquid lies 1350 and 1356 J/mol below the all-solid minimum at their own lower thresholds. These exploratory crossings alone would select a poor description of a narrow melting interval.

## Priorities and stop decisions

1. Trace the two reports to original compositions, heat histories, independently resolved endpoints and phase identities. If the signal is unresolved, keep it in the historical comparison and withhold reaction claims.
2. Repeat the four inequalities for a documented binary replacement propagated through every mixture. Seek the smallest change to independently constrained LiF–RbF and KF–RbF energies that removes the contradiction. Use available calorimetry and activities to bound changes. A positive contradiction stops the family. A nonpositive result only permits further testing.
3. For survivors test each feasible trial liquid replacing a small fraction of the solid hull at the lower temperature. Check global tangent support, phase splits, curvature near faces and reaction amounts. Stop on a violating competitor, a confirmed slope reversal or worse protected maximum error. Promote only after the planned equal-system RMS and independent transfer checks. The present results support a conditional methods study.
