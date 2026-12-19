# Cycles 10–12 | What response must a molten-salt model produce?

Proposed research after [cycles 7–9](../CYCLES79.md). Only the nominal two-feed pilot below has been run for this plan. Use the [frozen protocol](../PROTOCOL.md). Start from the observed temperature contrasts, ask what thermodynamics they demand, then test one new molecular mechanism. Keep the binary and ternary tests linked through chemical potentials.

## Cycle 10 | Separate composition response from heat of transfer

**Hypothesis.** A large liquidus contrast over neighboring feeds requires an unusually strong directional liquid response, an unusually small heat of transfer, or a change in the interpretation of the measurements or phases. Use a necessary inequality to distinguish these possibilities without choosing an equation.

At fixed pressure and trial solid composition w let D(x,T;w)=w·μᴸ(x,T)−gˢ(w,T), using consistent molar units. A positive value favors precipitation. Suppose the two temperatures are equilibrium final melting, the liquid has a single upper crossing and the test liquid can be evaluated at both compositions. Let x be the colder feed, y the hotter feed, L=Tₓ+10 and U=Tᵧ−10, with L<U. Success requires D(x,L;w)≤0 for every solid and D(y,U;w)>0 for at least one. For a winning trial at U, hold w fixed throughout. No common winning solid at the two feeds is required. Then

    C = [D(y,U;w)−D(x,U;w)]/U
    Q = D(x,L;w)/L−D(x,U;w)/U
    C > Q.

The solid energy cancels from C. By Gibbs–Helmholtz, Q is the integral of w·h̄ᴸ(x,T)−hˢ(w,T) over inverse temperature from 1/U to 1/L. This is a **transfer enthalpy** for a fixed trial crystal, not the pure heat of fusion. Evaluate offsets directly when a trial requires metastable continuation. Split integrals at known phase transitions. This test is necessary only. A model passing it must also meet both signs and global equilibrium.

For the straight path z=x+u(y−x), v=y−x, let the positive semidefinite liquid Hessian at U on the tangent plane be bounded above by M times the ideal Hessian RT diag(1/z). Gibbs–Duhem gives w·dμ=(w−z)ᵀG″v du. Cauchy–Schwarz in this metric yields

    C ≤ RM ∫₀¹ sqrt[(Σ wᵢ²/zᵢ−1) (Σ vᵢ²/zᵢ)] du.

Thus the data impose a quantitative tradeoff between M and mean transfer enthalpy. For unspecified w the first factor is at most 1/min(zᵢ)−1. If the liquid splits on the path, revisit the phase envelope. Apply the bound only to physically compatible single-phase continuations.

### Nominal pilot

[Code](contrast.py) · [Drive differences](NaF_pilot.csv) · [Geometric factors](geometry.csv). Run `python research-cycles/cycles10-12-plan/contrast.py` from the project root. The inputs are the archived records and liquid/solid functions. No coefficients are estimated.

NaF–KF–CsF records 15 and 751 give L=861.20 and U=937.67 K. For pure NaF as the trial crystal, Study 38 gives C=0.346 and Q=2.333 J/(mol K). SP gives 0.424 and 2.736. Keeping Q unchanged would require C to exceed 6.75 and 6.45 times the respective values. At the Study 38 mean transfer enthalpy of 24.63 kJ/mol, the maximum curvature ratio along the path would have to exceed 5.32. Conversely, a cap M=2 would require mean transfer enthalpy below 9.25 kJ/mol for this trial. The cap is illustrative. Neither number is a measured property. This test cannot establish phase identity or rule out an untested crystal. The [original records](../cycle1/FINDINGS.md) include a replot and a reported eutectic. Keep source correlation and event identity explicit.

### Work and decision

1. Enumerate physically available crystal compositions, including solution phases. Check the difference between pure NaF and the entire allowed set. Bound directions and thermal terms independently, including intervals for digitization, feed assay and solid model. Use the common reference set first and Study 39 separately.
2. Extend to 749–754, then 517/523 with record 524 as a single-feed drive and phase-identity test. Compare observed and calculated first and last events separately. Retain IDs 108/120 as the incompatible same-feed control. Do not infer widths from the 10 K engineering goal.
3. Produce a table of C, Q, their gap, active crystal, uncertainty and the physical change required. Include an explicit feasible/inconclusive/excluded classification with assumptions. If all supported phases fail under justified bounds, direct that case to source or phase reassessment. Continue molecular tests on the remaining challenges and still score the complete ledger.

**Brainstorm before 11.** Which missing input would most reduce ambiguity, a partial heat, an activity ratio, or a last-solid identity? Carry the answer into the binary tests. Treat any response inferred only from the model as a sensitivity scenario.

## Cycle 11 | Build a binary free energy from integrated constraints

**Hypothesis.** Cycle 7 lost information by matching Γ locally. Activities depend on weighted integrals of Γ. Preserve those integrals first. This extends the earlier [NaCl–RbCl activity feasibility test](../cycle3/CONSISTENCY.md) into a constructive binary equation.

For smaller-cation fraction x put K=gᴱ″/(RT)=(Γ−1)/[x(1−x)]. Then

    μ₁ᴱ/(RT) = −∫ₓ¹(1−u)K(u,T) du
    μ₂ᴱ/(RT) = −∫₀ˣ u K(u,T) du.

The two infinite-dilution excess potentials fix signed area and first moment of K. Use a two-term kernel K=a+b(2x−1). With m₁=μ₁ᴱ(0)/(RT), m₂=μ₂ᴱ(1)/(RT), the exact inverse is a=−(m₁+m₂), b=3(m₁−m₂). For a third independent integral, allow one term c[6x²−6x+1], orthogonal to both endpoint weights. It changes the interior with no endpoint shift. An equimolar gᴱ constrains c directly because gᴱ(1/2)/(RT)=−a/8+c/32. This low-order form is algebraically related to conventional excess polynomials. The test is whether the physical constraints and projection generalize.

1. Compare exact endpoint moments with integral windows from finite activities. Never extrapolate a measured dilution limit without an uncertainty model. For missing endpoints use the same frozen parent functions as cycle 7 for a paired compression test. Label [Sangster–Pelton](https://doi.org/10.1063/1.555803) inputs as assessed controls. Do not use the test liquidus to infer a moment. If a third integral is absent keep c=0 or report a feasible interval.
2. Use fixed inverse-temperature continuation from the parent values and partial enthalpies. For purely affine inverse-temperature kernels, excess Cp is zero. Test an inherited thermal term only with independent caloric constraints and explicit cost. At every T certify Γ>0 by stationary points or interval bounds. For infeasible moment sets, report the inconsistency and use a positive exponential-family reconstruction only as a separately counted diagnostic. No unreported clipping or optimized shape adjustments.
3. Prioritize LiF–RbF IDs 432–434 and LiCl–CsCl ID 8. Include NaF–KF as a shape control, and leave NaF–CsF out of model choice. Compare Li-side μ, equimolar apparent Cp, both historical diagram versions, projected descendants and panels 10c/10d. Use the same symmetric binary extension across all mixtures.
4. Report parent-reconstruction errors separately from experimental errors. Advance a candidate only if integrated potentials and relevant held-out thermal/phase evidence improve without distorting established curves. If not, retain the original parent and identify the missing moment.

**Brainstorm before 12.** Decide whether the remaining error has a consistent sign in the composition response C or in Q. Use that sign to specify a falsifiable prediction for a molecular interaction. Freeze mechanisms, parameter accounting and the held-out groups before scoring.

## Cycle 12 | Test a closed coordination loop against an open chain

**Hypothesis.** The three independent edges of cycle 8 cannot capture compatibility around a closed path. A local loop may penalize incompatible preferred contacts or reward cooperative order. Its sign should follow from inherited pair interactions. A discrete loop expansion is motivated by [Chertkov and Chernyak](https://arxiv.org/abs/cond-mat/0603189). The mapping to a molten salt is a hypothesis.

Use effective cation contacts mediated by the common halide. Build a positive symmetric matrix Kᵢⱼ=exp[−εᵢⱼ/(RT)] from independently frozen pair exchange energies. Do not use a total binary mixing Gibbs energy as a bond energy. Normalize with the same reference and coordination convention in the controls. For positive activities z, set B=diag(√z)K diag(√z). For a ring of n sites, Z=tr(Bⁿ). At fixed composition use the per-site free energy

    fₙ(x)=RT sup_η [x·η−ln Z(exp η)/n].

Fix one activity gauge. Compare to the infinite chain with ln Z/n replaced by ln λmax(B) and independently optimize the fields for each. Both have the same number of edges per site. Their difference isolates a finite-cycle effect. Compare n=3 and 4 as abstract graph tests and include the noninteracting limit. A nearly bipartite preference should distinguish odd from even loops. Avoid inferring specific local geometries from temperatures alone.

1. Subtract pure references and remove the binary part of the ring-minus-chain difference with the same binary extension used in cycle 11. Test pure, binary, label permutation, identical-ion splitting, edge conservation and spectator limits. If binary subtraction introduces a clone artifact, reject that extension. Treat the residual as a replacement for prior entropy corrections, with an explicit no-loop control.
2. Derive first derivatives from the constrained optimum and curvature from the projected inverse occupancy covariance. Re-equilibrate fields when differentiating in temperature. Verify using differences of the minimized function. Positivity of each cluster free energy does not prove convexity of their difference. Check total stability and phase support before interpreting temperatures.
3. Use a five-choice core with a ring length, one inherited energy prescription and one sharing convention as the initial eight-choice design. Allow a single feature trigger only if fixed in advance. Recount all retained binary and thermal decisions. Separate over-budget diagnostics and do not stack improvements counted under different budgets. If no independent contact-energy scale exists, report a sensitivity comparison only.
4. Screen C and Q, the fixed 524 inequalities, and the 15/751 separation before scoring. Validate on all 391 rows and separately on the 29 qualified rows. Withhold by chemistry, source, broad provenance, halide and cation. Check the eight curve sections, thermal data, pressure and alternate crystal model. If the loop has the wrong sign or inadequate magnitude, document the negative result and stop increasing its amplitude.

## Decision shared by all three cycles

Keep the original ledger, strict |ΔT|<10 K per eligible event, uncertainty coverage, maximum distance beyond a width, point RMS, equal-system RMS, maximum, mean of the four worst system maxima, number above 40 K and fully passing systems. Assess stability, phase identity, mass balance, curves and caloric consistency. Require a lower withheld maximum, no higher equal-system RMS, preservation of every passing system and no new severe event for promotion. Keep the ten-choice liquid budget including implicit decisions, no continuous liquid fitting and no new molecular simulations. Full-ledger success is impossible at the two unchanged LiF–CsF records even allowing their printed widths. Keep this visible separately from advances on the compatible subset. A model-independent constraint or a discriminating measurement recommendation is a useful result even when no new model qualifies.
