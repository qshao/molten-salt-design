# Which collective mechanism could work?

## Start with the signs

Write D = w·μ(liquid) − g(solid,w) per mole of neutral salt formula units. Positive D favors precipitation of a solid of composition w. Assume fixed pure references, solid Gibbs energies and feasible compositions from Study 38, equilibrium final melting, and a conventional single upper crossing. The following are necessary one-sided tests under the strict 10 K rule. They are insufficient to establish an accurate liquidus. [Original phase maximizations](../cycle10/results/equilibria.csv) · [Rb check](../cycle10/results/independent_events.csv)

| ID and test temperature | Required maximum D | Study 38, J/mol | Constraint on the liquid correction |
|---|---:|---:|---|
| 15 at 861.20 K | <0 | +402.57 NaF | δμ(NaF) < −402.57 |
| 751 at 937.67 K | >0 | −1424.93 NaF | Some w·δμ must exceed 1424.93, with a larger shift if that crystal starts lower |
| 524 at 904.15 K | <0 | +1208.54 (K,Rb)F | 0.02132 δμ(KF) + 0.97868 δμ(RbF) < −1208.54 at the old maximum, then reoptimize |

**Sign theorem.** At each T let f be any differentiable molar correction with f(eᵢ)=0 at all pure vertices. Its partial molar change is δμᵢ=f(x)+(eᵢ−x)·∇f(x). For convex f the supporting plane at x is below f(eᵢ), hence every δμᵢ≤0. Every solid composition is a nonnegative combination and no crystal can pass 751. For concave f the inequality reverses and 15 and 524 fail. Sums with nonnegative constant weights preserve each sign restriction. This argument concerns the *correction*. Stable total Gibbs energy still requires nonnegative total curvature. Opposite curvature at different temperatures or in different regions is possible.

**Where does curvature have to change?** Put Y equal to feed 751, v=e(NaF)−Y and z=Y+sv. Integration by parts gives

    δμ(NaF,Y) = −∫₀¹ (1−s) vᵀ H_f(z) v ds.

The pure reference vanishes and the boundary term vanishes even for ideal logarithms. For the parent mixing Gibbs function the positive integral is 9470.86 J/mol. Independent 24- and 48-node quadratures of its excess part plus the analytic ideal part reproduce −μ_mix. If NaF is last, this integral must fall by **more than 15.05%** at 937.67 K. This is a weighted path average, not a pointwise reduction. A check of the [integral](results/radial.csv) is in figure.py.

At the same T the nearby feeds X=(.24,.21,.55) and Y≈(.25299,.20648,.54053) in NaF/KF/CsF order require a steep local increase of NaF activity if the thermal term stays fixed. The [cycle 10 transfer relation](../cycle10/REVIEW.md) gives an added contrast above 1863.25 J/mol, or activity ratio above 1.324 from 1.042. These two requirements together favor local stiffening along X→Y and compensating softening beyond Y. They also allow a different thermal response. If the contrast stays fixed the mean transfer enthalpy must fall from 24.63 to below 3.65 kJ/mol. An activity measured far above the liquidus needs a partial enthalpy for thermal continuation. A total fusion heat cannot substitute.

## A trial with a conserved allocation of local environments

Assume two local halide environments for each neutral formula unit. A fixed fraction q of favorable environments is shared. With pᵢ the fraction of species i using one, let

    f = min Σ xᵢ [RT KL(Bern(pᵢ) || Bern(q)) + (pᵢ−q) εᵢ]
    subject to Σ xᵢ pᵢ = q.
    pᵢ = logistic((λ−εᵢ)/RT),  λ set by the constraint.

The pure salt has pᵢ=q and f=0. Adding a constant to all preferences does nothing. The entropy is the cost of sorting fixed populations. Define wᵢ=xᵢpᵢ(1−pᵢ), W=Σwᵢ and ε̄=Σwᵢεᵢ/W. For temperature-independent preferences,

    vᵀH_f v = RT (v·p)²/W,    Σvᵢ=0
    h = Σ xᵢ(pᵢ−q) εᵢ
    Cp = Σ wᵢ(εᵢ−ε̄)²/(RT²).

Differentiate the population constraint to get the rank-one curvature and the energy variance after eliminating λ. The raw term is convex. Even arbitrarily large preferences alone fail the sign theorem.

**Scale test.** The maximum extra curvature relative to ideal is Varₓ(p)/W by weighted Cauchy–Schwarz. For a=min pᵢ, b=max pᵢ, w(p)=p(1−p),

    Varₓ(p)/W ≤ (b−a)²/(√w(a)+√w(b))² ≤ sinh²[(max ε−min ε)/(4RT)].

For the first step use Var≤(b−q)(q−a), bound W below by the chord of w at q, then maximize the ratio over q. For the second, write a,b as logistic functions. The square root of the middle expression equals sinh of one quarter of the logit gap divided by cosh of one quarter of the logit sum.

Apply cycle 10's positive-operator inequality to the added Hessian alone. For fixed thermal loss Q the added ceiling must exceed (Q−C_parent)/(R F), where F is the [path factor](../cycle10/response.py). NaF gives the least restrictive vertex, 4.535 times ideal. The corresponding necessary single-site span exceeds **46.78 kJ/mol**. This extra bound is conditional on unchanged Q, one population per formula unit and the raw positive semidefinite term. The direct test recomputes Q. [All vertices](results/bound.csv)

**Test choices.** Use the cycle 12 induction energy per effective contact P=−B/6. Take εᵢ=P(i,Cs)−P(i,Li) as a preference contrast for two limiting environments, regardless of the cations present. This is a descriptor proxy for polarization. It does not assert discrete Li or Cs sites in salts lacking those species. The Na/K/Cs span is 13.825 kJ/mol and the analytic ceiling is 0.210. Test q=¼ and ½ as sensitivity scenarios. Also subtract the [distance-weighted binary continuation](../cycle12/REVIEW.md) to preserve binary limits. Subtraction voids the sign and scale theorems for the residual. All variants remain diagnostics on Study 38. The raw versions change the binaries. A future five-choice core would also have to count the allocation, preference convention, site count, capacity and projection, exhausting ten before any extra choice.

| Trial | Δ NaF contrast, J/mol | Required gap still open, J/mol | Max D at 15 | Max D at 751 | Max D at 524 |
|---|---:|---:|---:|---:|---:|
| Study 38 | 0 | 1863 | 403 | −1425 | 1209 |
| Full ¼ | 48.65 | 1639 | −467 | −2362 | 1097 |
| Full ½ | 45.44 | 1562 | −437 | −2343 | 1120 |
| Residual ¼ | 1.01 | 1857 | 384 | −1438 | 1209 |
| Residual ½ | −0.88 | 1866 | 408 | −1422 | 1208 |

Gap is U times the minimum Q−C across the five trial vertices, U=937.67 K. Passing requires a negative gap. The full terms switch the maximizing solid at 751 to (K,Cs)F and still fail. The residual corrections almost disappear. All four test states including the prior instability at 741 have positive local total curvature. This limited result cannot establish global stability. [Implementation](capacity.py) · [Numerics](results/capacity.csv)

## Next hypotheses, in order of information gained

1. **Constrain the admissible response before choosing a functional form.** On both NaF–KF–CsF cuts, solve a convex feasibility problem for values and partial derivatives of one mixing potential at the observed feeds and pure anchors. At fixed T enforce supporting planes, gⱼ ≥ gᵢ + μᵢ·(xⱼ−xᵢ), and test a lower curvature floor by subtracting a fraction of ideal mixing first. Add the Bregman inequalities for an upper curvature ceiling using ideal mixing minus the scaled candidate. Enforce both melting bands by enumerating possible surviving crystals and maximizing over every competitor. For continuous solid solutions use exact separation of violated constraints. Couple temperatures by bounds on partial enthalpies and on integrated heat capacities, keeping unknown widths unknown. Start with the least restrictive physical bounds. A feasible finite grid leaves the smooth extension open. An infeasibility result requires a verified certificate and explicit hypotheses. Compare both assays and digitization stresses. This answers which response must change before spending another coefficient.

2. **Test a shared strain with a competing relaxation.** A homogeneous global population simply sorts species. Instead let a strain u change both compact-site preferences and a local packing penalty. One starting energy is g₀ + minᵤ [f(x,T,ε+u b,q) + K u²/2 − u D(x)], with D a size-mismatch stress vanishing in pure salts. Eliminate u only where Fᵤᵤ>0 and check the other minima. The relaxed curvature is Fₓₓ−FₓᵤFᵤₓ/Fᵤᵤ. This explicitly separates the positive constrained part and the softening after equilibration. Relaxation alone cannot supply the missing positive response. In particular a constant q with a weak field can still fail the 46.78 kJ/mol scale test if all other terms only soften and Q stays fixed. Use an independently constrained elastic or caloric scale or stop. For a single relaxed coordinate the derivative correction obeys (Δg_TP)²=(−Δg_TT)(−Δg_PP), comparing relaxed and clamped responses. Multiple modes give ≤. This ties expansion, heat capacity and compressibility at the same state. Our separate isotherms and heat series cannot determine these derivatives together. Replace an existing mechanism to stay within ten choices.

3. **Test a different crystal and an experimental interpretation in parallel with the liquid hypothesis.** At 524 the existing first-melting error is +5.83 K and final error +60.12 K. A rate-resolved phase assignment has more value than another universal liquid amplitude. For 15/751 recover the primary DTA traces, mass versus mole basis, assay and last solid. The [four-marker test](../cycle1/FINDINGS.md) already constrains shifts of existing solids alone. If diffraction supports a missing Na/Cs-bearing phase, redo the drives with that stoichiometry. Keep 108 and 120 distinct, including the original flag. A finite-wavevector peak in [FLiNaK neutron scattering](https://www.sciencedirect.com/science/article/pii/S0022311520304736) cannot by itself give the zero-wavevector neutral concentration susceptibility of another melt.

Only open a symbolic search after a term passes the signed and thermal tests under independently defensible scales. Combine Gibbs potentials before differentiating, including all derivatives of any composition weights. Require pure and binary limits, identical-species invariance, smooth phase branches, no unexplained turns, stable total heat capacity, constrained Hessian and mass-balanced split checks. Recompute the 391-row RMS, equal-system RMS, peak, width coverage and each strict failure with the source, system, cation and halide withholding scheme. Reject improvements that shift extreme errors to another family.
