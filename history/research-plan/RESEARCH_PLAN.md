# Predicting when molten salts freeze

**Revised after two independent AI reviews**  ·  17 December 2026  ·  Study 39 and follow-up

## 01   Decision

**Keep Study 38 as the reference. Pause expansion of the symbolic tree.** Two independent reviewers examined phase equilibrium and molecular thermodynamics. Both found that the next proposed pair of liquid terms fails on LiF–KF–RbF if both historical reports describe final melting. The first question is what froze, at which composition and at which point in the melting interval.

**Goal.** Every eligible prediction must miss by **less than 10 K**. Evaluate experimental uncertainty, reaction identity, curve shape and transfer separately. No current model qualifies. The best working reference has 15.16 K RMS and 60.31 K maximum error. Two conflicting historical observations already prevent a universal claim on all 391 records.

| What we have | What it supports | What it cannot establish |
|---|---|---|
| 391 temperatures in 34 chemistries | A common retrospective comparison, with 245 passes for Study 38 | Independent validation or engineering accuracy |
| A common Gibbs framework and distinct ion-selected terms | Smooth phase-specific derivatives and reproducible tests | Unique microscopic structures or quantum charge transfer |
| Bounds on stable liquids and feasible solids | Rejection of some explanations without parameter optimization | The actual identity of a missing phase |
| A comparison of 19 modeled melting intervals | A way to distinguish liquid partitioning, solid relaxation and phase competition | The cause of measurement errors |

### What changed after review

1. **Test the solid products first.** Neither crystal model can support one proposed three-solid reaction at the printed composition, whatever liquid equation is chosen. A two-solid trough is still possible. Check the original event and LiRbF₂ stability before changing the liquid.
2. **Retire the proposed two-term repair under the nominal assumptions.** The two-feed worst error has a lower bound of about 21.6 K with the original solids and 42.9 K with the two-contact solid. One event remains unverified. Section 10 gives the conditional argument.
3. **Reject the first alternative after testing it.** A six-neighbor elastic replacement improves one troublesome ternary but raises overall RMS to 17.57 K and the worst error to 72.91 K. Use it as a control. Section 11 records the test and the decision.

### Next deliverable

A source-by-source reaction table and a reproducible map of which phase and binary assumptions survive. Start with the two LiF–KF–RbF feeds, then LiF–RbF and KF–RbF. Keep LiCl–CsCl as an independent chemical challenge. The methods study can proceed with sparse data. A predictive model claim requires new validation.

**Scope.** Common-F and common-Cl liquids with Li, Na, K, Rb and Cs. Pure formula units anchor the model. The studies do not establish transfer to fuel mixtures. No new simulations or continuous fits were used.

[Phase review](reviews/phase-equilibrium.md) · [Molecular review](reviews/molecular-models.md) · [Checks](review_checks.csv) · [Evidence](EVIDENCE.md)

## 02   What the earlier projects taught us

### Mathematical thermodynamics

The earliest work asked what a stable free energy can represent. It distinguished restrictions imposed by a finite Redlich–Kister expansion from those imposed by stability itself. A stable binary can realize extreme limiting activity coefficients. An apparent ceiling may belong to the chosen function family. The ternary work showed why a direction grid can miss instability near a face. The proposed universal count of stability contacts failed on nonlinear families. Closed-loop association studies and the curvature analysis motivated explicit tests of phase topology.

**Retain** counterexamples, inequalities and independent numerical checks. A negative result must name the phase list, reference states, function class and temperature interval. This principle led directly to the solid constraints in Studies 38 and 39.

### Concentrated aqueous salts

The archive spans finite hydration, ion association, cooperative occupancy, reactive crowding, two-state water, screening and dielectric response, statistical corrections, heat-capacity kernels, shared-ion and salt-specific rules, physical symbolic trees and external EOS comparisons. The development review catalogued 190 reports and ranked 13 families. The six-salt campaign closed through aqueous Trial 38 at 298.15 K. Its numbering is separate from molten-salt Study 38.

| Six-salt mean RMS / worst | Osmotic coefficient | Enthalpy, J/mol | Relative Cp, J/mol/K |
|---|---:|---:|---:|
| Reactive control | .00512 / .05907 | 55.6 / 166.3 | 5.41 / 41.56 |
| Conditional vacancy response | .00512 / .05907 | 55.6 / 166.3 | 4.19 / 21.56 |
| Reduced PSC W/U/B | .00795 / .09862 | 86.7 / 860.5 | 0.85 / 2.16 |

Cooperative hydration and association gave real conditional gains. LiCl retained a premature heat-capacity maximum. Changing allowed coefficient ranges changed rankings. Good reference-temperature activity and enthalpy left second temperature derivatives poorly identified. Neither a special Li quantum mechanism nor broad superiority over PSC was established. Keep this campaign closed. Its durable lesson is to test derivatives and whole curves with the same parameter bank.

### Polyzwitterions and Project A

The two-tier polymer hydration benchmark met its consistency criterion on 0/36 concentration, 0/10 molar-mass and 0/33 NaCl units. Both archived hydration/contact banks showed negative curvature at six salted states. Sorption, nonfreezing water and dissolution heat probe different initial and final states. Reopen only with compatible preparation history, salt partition and polymer osmotic or virial data.

Project A subsequently completed its MgCl₂/MgSO₄ pilot. Binary-only Pitzer gave water-activity RMS/worst .00269/.00531 on 28 points. The richer stock configuration gave .00121/.00288. ZSR covered none on that subset. An independent same-system series with matching binary coverage remains the condition for reopening. **A better-informed baseline can win without identifying the missing physics.**

## 03   How the molten-salt program evolved

| Stage | What we tried | Lesson for the next cycle |
|---|---|---|
| Identifiability and FLiNaK | Fixed the binary faces and a ternary eutectic, then varied stable curvature. Added a fusion-heat constraint. | Stable examples still differed by about 19 K after matching the heat. A single invariant fixes local values and slopes incompletely across the diagram. |
| Binary thermal functions | Matched-composition calorimetry, inverse-square excess Cp, two-state and cooperative ordering, vibrational entropy, connectivity and loops. | Different microscopic pictures give comparable thermal observables. Vibrational shifts could supply entropy with little Cp. Use the inverse-square law as a control. |
| Shared molecular framework | Local fields, strain, continuous and discrete modes, coordination counts, dipole and directional responses. | Keep the common Gibbs architecture. A better LiF–KF phase curve still left an enthalpy miss of 1.465 kJ/mol at 9.71 mol% LiF. |
| Consistency and Study 28 | Thermal sensitivity grids, electronic response, charge relaxation, activity and vapor constraints. | Trace passed 306/441 inherited cases and its successor 332/441. Dipole reduced the earlier extreme. These are scenario counts with different reference conventions. |
| Studies 29–31 | Statistical networks, shared fluoride, competing electronic states, first melting and Cs vapor. | One model reached 5.16/8.19 K RMS/peak on seven invariant temperatures and 86.55 K peak on upper markers. Coordination labels and the measured event matter. |
| Studies 32–34 | Separate ternary mechanisms, four-layer symbolic grammar, hierarchical response. | Under one composition convention the held-curve peak improved from 62.85 to 56.57 K while RMS rose from 20.46 to 21.46 K. The gain vanished under printed labels. |
| Studies 35–36 | Added chlorides and Rb, pure-to-four-cation hierarchy, physical classifiers, association, overlapping coordination and competing solids. | Overlap substantially improved the common ledger. Omitted-pair gains did not establish transfer across halides. The new data exposed hard contradictions. |
| Studies 37–38 | Inferred exchange directions from coexistence, tested distinct terms for triples, checked slopes, stability, holdouts and vapor transfer. | Recovering LiF–KF–CsF reaction order was useful. The largest improvement came from selecting different entropy terms. Transfer and experimental widths remain weak. |
| Study 39 | Calculated solidus and liquidus separately. Tested Na in a K–Rb solid, temperature-dependent ordering and solid feasibility bounds. | Correct lower endpoints can coexist with worse upper endpoints. The two-contact term remains a falsifiable hypothesis. |

**What “symbolic” means here.** The strongest evidence comes from enumerating structured Gibbs functions, with empirical structure selection. It does not demonstrate that a trained neural network transfers. Keeping the mechanism dictionary small makes the negative results scientifically legible.

## 04   What improved on the same 391 records?

Temperatures in K. Point RMS weights readings equally. System RMS takes the square root of the mean of the 34 within-system mean squared errors. The maximum is the largest absolute error. The SP row uses the project’s Sangster–Pelton binary correlations with symmetric extrapolation and the common phase calculation.

| Liquid or variant | RMS | System RMS | Maximum | Below 10 K | Systems all passing |
|---|---:|---:|---:|---:|---:|
| Study 35 liquid, Study 36 solids | 46.14 | 51.86 | 172.05 | 121 | 2 |
| SP comparison | 18.26 | 29.22 | 97.94 | **256** | 6 |
| C1 pair reference | 18.06 | 28.64 | 108.52 | 229 | 6 |
| A3 chemical association | 18.00 | 25.61 | 87.44 | 231 | 8 |
| V12 overlapping coordination | 16.87 | 20.73 | 76.35 | 228 | 6 |
| JV12 neighbor response | 16.69 | 20.60 | 73.74 | 224 | 7 |
| Study 37 selective exchange | 15.89 | 20.35 | 76.35 | 237 | 6 |
| **Study 38, one blocked state** | **15.16** | 17.97 | 60.31 | 245 | 8 |
| Study 38, two blocked states | 15.19 | **17.91** | **59.38** | 243 | 8 |
| Study 39 two-contact solid | 15.62 | 20.00 | 82.38 | 244 | 8 |

Study 38 preserved all 302 binary predictions of V12. Its improvement over Study 37 came from the 89 larger-mixture records. The wider structural search tried 200 combinations and rejected 36 for sampled instability. We retain one blocked state for coverage and the two-blocked-state alternative as the closest worst-case competitor.

### Matched comparison by number of cations

| Cations / halide | n | Study 38 RMS / max | SP RMS / max | Passes 38 / SP |
|---|---:|---:|---:|---:|
| Two / F | 140 | 14.68 / 48.63 | 17.55 / 64.72 | 78 / 88 |
| Two / Cl | 162 | 11.90 / 53.49 | 7.40 / 32.59 | 126 / 146 |
| Three / F | 81 | 20.89 / 60.31 | 29.55 / 97.94 | 37 / 22 |
| Three / Cl | 5 | 13.72 / 22.60 | 25.65 / 45.36 | 2 / 0 |
| Four / F | 2 | 4.83 / 5.46 | 23.68 / 24.20 | 2 / 0 |
| Four / Cl | 1 | 21.09 / 21.09 | 57.05 / 57.05 | 0 / 0 |

**The clearest gain is on the ternary panel.** Study 38 passes 39/86 against 22/86 for SP. The binary panel reverses that comparison, 204/302 against 234/302. Overall, 199 pass both, 46 only Study 38, 57 only SP and 89 neither. The two quaternary fluoride observations follow the same CsF addition path. There is no basis for concluding that four cations are easier.

## 05   Where the largest errors come from

I joined the SP and Study 38 rows by ID and checked the cation and halide identities, composition and temperature. The classification uses calculated minus reported temperature. For each feed b define the largest precipitation drive

    D(b,T) = max over permitted solids j and compositions y of
             [ y · μᴸ(b,T) − gⱼˢ(y,T) ].

Positive D favors a solid. For one normal freezing crossing, strict success requires D at the reported temperature minus 10 K to be positive and D at plus 10 K to be negative. These signs reproduced all 391 pass/fail classifications. Reject a model that hides further crossings or liquid instability.

| Study 38 outcome | Count | Share of squared error | Consequence |
|---|---:|---:|---|
| Within target | 245 | 6.9% | Protect successes during transfer. |
| Too high even with pure solids alone | 51 | 36.0% | Mixed-solid tuning cannot reach the target with this liquid, these pure anchors and these labels. |
| Other high predictions | 28 | 11.7% | Check whether the winning mixed solid or compound is too stable. A fix is not guaranteed. |
| Too low | 67 | 45.5% | Check missing stable phases and liquid overstabilization. Adding another purely attractive liquid term can worsen these cases. |

The pure-only lower bound has RMS 9.10 K and peak 53.49 K. Shares describe the original errors.

### Five high-priority systems

| System | n | Squared error share | Study 38 / SP RMS, K | Why it matters |
|---|---:|---:|---:|---|
| NaF–KF–CsF | 20 | 12.7% | 23.91 / 22.23 | Both miss the high NaF branch. Resolve panel 10a before assigning a new force. |
| LiF–KF–CsF | 28 | 10.9% | 18.67 / 21.04 | Preserve the eutectic–peritectic order while fixing the LiF-rich slope. |
| NaF–CsF | 33 | 10.8% | 17.14 / 15.30 | Misses of both signs. Check its contribution to the two Na-containing ternaries. |
| LiCl–CsCl | 26 | 10.7% | 19.25 / 7.77 | SP passes 25/26 versus 12/26. Audit LiCl activity and compound identity. |
| LiF–RbF | 10 | 8.7% | 28.03 / 8.33 | Three adjacent errors exceed 40 K. Audit the axis, transition labels and liquid asymmetry. |

These five account for 117 records. The RbF ternaries remain separate tests despite sparse sampling.

**Required changes to the drive.** ID 751 needs a rise of more than 1.425 kJ/mol in the maximum drive at the low threshold. ID 736 needs a drop exceeding 0.824 kJ/mol at the high threshold. Neither value alone identifies which free energy must change.

## 06   A new diagnostic for liquid–solid partitioning

**Question.** Why can a model match first melting yet miss complete melting by tens of kelvin? Compare its liquid chemical potentials at the incipient liquid composition x and the total feed b, both evaluated at its calculated solidus Tₛ. The latter is a hypothetical continued liquid. Denote the difference by Δμ = μᴸ(b,Tₛ) − μᴸ(x,Tₛ).

Let yⱼ be coexisting solids with nonnegative amounts wⱼ at the all-solid limit, so that b = Σ wⱼ yⱼ and Σ wⱼ = 1. Each satisfies yⱼ·μᴸ(x,Tₛ) = gⱼˢ(yⱼ,Tₛ). Define four nested quantities at the feed.

| Quantity | Definition | Interpretation |
|---|---|---|
| A | b·Δμ | Bulk free energy above the tangent at x |
| F | maxⱼ yⱼ·Δμ | Largest drive with coexisting solids fixed at their solidus compositions |
| H | Largest drive after reoptimizing compositions of those phases | Same phase labels, relaxed compositions |
| M | D(b,Tₛ) | All allowed competitors |

The weighted mean of the fixed drives equals A, so F ≥ A. Enlarging the allowed solid set gives M ≥ H ≥ F. Convexity of the liquid on the segment gives A ≥ 0. Thus M splits into four nonnegative terms under the stated conditions. **M = A + (F−A) + (H−F) + (M−H).** The order of relaxation is fixed here. Changing the phase representation can change the attribution.

### Calculated contributions in J/mol of salt

| ID and mixture | Bulk A | Exchange F−A | Relaxation H−F | Competition M−H |
|---|---:|---:|---:|---:|
| 12 · FLiNaK | 0.8 | 56.0 | 0.2 | 0 |
| 13 · LiF–NaF–CsF | 17.7 | 1,171.1 | 7.0 | 0 |
| 16 · LiCl–NaCl–KCl | 27.8 | 8.7 | 178.7 | 0 |
| 515 · LiF–NaF–RbF | 99.9 | 233.6 | 0 | 669.2 |
| 520 · LiCl–NaCl–KCl–RbCl | 152.9 | 557.5 | 1,156.0 | 0 |
| 523 · LiF–KF–RbF | 142.3 | 1,694.1 | 0.1 | 0 |
| 524 · NaF–KF–RbF | 314.2 | 791.0 | 203.4 | 0 |

For a small composition displacement, A is second order while deviations of individual fixed drives from their mean can be first order. The largest term may therefore reflect geometry alone.

The exchange contribution is largest in **15 of 19** baseline calculations. Solid relaxation leads in two and competition in two. This describes the model’s own driving force. Causation of the experimental errors remains unresolved. Even the good FLiNaK case is exchange-dominated. A wide interval may be physical. Compare predicted and measured endpoints before trying to narrow it. Drive in J/mol cannot be converted to a temperature shift without the temperature derivative along the active phase branches.

## 07   The decisive test uses two compositions

Use LiF–KF–RbF as a controlled comparison. In both cases the K–Rb crystal competes with LiF, and the two-contact solid changes the same binary free energy. The model predicts opposite consequences because the leading solid at the feed changes. A true eutectic has coincident endpoints. For both to be within 10 K of one value, they must be less than 20 K apart. This condition alone is insufficient. All compositions are mol% in Li/K/Rb order.

| Feed and solid | Solidus, K | Liquidus, K | Span, K | Exchange term, J/mol |
|---|---:|---:|---:|---:|
| 50/24/26 · original | 675.85 | 721.28 | 45.43 | 1,001 |
| 50/24/26 · two contacts | 706.61 | 721.28 | 14.67 | 336 |
| 40/32.5/27.5 · original | 675.47 | 754.10 | 78.64 | 1,694 |
| 40/32.5/27.5 · two contacts | 705.38 | 795.53 | 90.16 | 2,208 |

At 50% LiF, pure LiF controls the upper crossing. At 40% LiF, the mixed crystal controls it. Changing only that crystal raises the second liquidus by 41.43 K. This is why optimizing lower temperatures alone selected an appealing but unreliable mechanism.

### Three competing explanations

**A · Phase assignment or missing solid.** The reported peak could be first melting, another arrest or a true invariant. A different compound or unrecognized solid solution could also change the phase count. This branch has the strongest immediate evidence and costs least to check. Require composition, heating history, endpoint definition and phase identification. Preserve unresolved records as unresolved.

**B · Inadequate liquid exchange response.** A difference in Li and K/Rb chemical potentials can distort coexistence even when the average Gibbs correction is small. Test this only after a solid assemblage survives and its inherited binaries have passed independent tests. The proposed two-term repair fails the conditional test in section 10.

**C · Ordering within the solid.** The Study 39 mechanism predicts an equimolar KF–RbF solid mixing enthalpy of −3.08 kJ/mol. The parent predicts +0.625 kJ/mol. The sign is a strong discriminant. Give this branch priority only if independent solid evidence supports it. The compound and partition data may justify a different phase model instead.

### The existing bounds limit all three proposals

Study 38 excludes one specific three-solid NaF–KF–RbF eutectic assignment for a broad class of convex K–Rb solids under the inherited Na–K assumptions. Study 39 excludes a fully solid LiF–KF–RbF mixture at 703.15 K with the current liquid, fixed alternative phases and temperature-independent K–Rb excess energy satisfying the nine binary upper constraints. A liquid competitor has a margin of at least 452 J/mol. Changing the assumed reaction, entropy, pure references or liquid can change these conclusions. Neither result proves an experimental error.

### A related check on the sodium salt

At 21/5/74 mol% NaF/KF/RbF the original liquidus is 954.27 K. NaF joins the K–Rb crystal at 906.15 K with 67% liquid. The last liquid disappears at 899.98 K. The reported 894.15 ± 10 K is close to that lower endpoint. The remaining liquid composition differs by 12.95 percentage points from the feed in its largest component difference. Temperature agreement alone cannot establish a eutectic.

## 08   How to construct the next model

**Start with a nested sequence of tests.** Keep pure-component functions and existing binary limits in every higher-order expression. When replacing a binary, record and propagate that change to every larger mixture before evaluating a ternary correction. Never use a different binary energy depending on which third ion happens to be present.

### A common vocabulary, distinct phase functions

For each phase α use its own molar Gibbs function. The liquid composition x and solid composition y are separate variables. Enforce a common supporting plane across phases and equality of chemical potentials for independently exchangeable components. Each phase may respond differently to the same descriptors. Use common reference states, derive all partial potentials from the respective energies and solve the global phase equilibrium.

A candidate local relaxation with a positive stiffness k and a generalized force f has an energy kq²/2 − fq. Eliminating q by minimization gives −f²/(2k). This offers a compact alternative to assuming that polarization always supplies a constant entropy correction. It is an effective response model. Thermal integration introduces a stiffness-dependent entropy term if k varies. Derive that contribution before interpreting a temperature trend.

1. **Binary control.** V12, the SP comparison and a documented alternative binary assessment should use identical pure references when compared as liquids. Separately preserve each assessment’s own phase and reference conventions. Mark shared calibration sources.
2. **Reaction test.** For each proposed reaction, find a supporting plane and nonnegative product amounts, with signed stoichiometry for peritectics. Check the solid free energies first. A failed product balance cannot be fixed through a liquid coefficient. Test a trough without imposing an invariant.
3. **One new mechanism only if warranted.** Require a measured activity, enthalpy or partition response that separates it from the surviving controls. The six-neighbor replacement has already failed the historical screen. Avoid counting the same induction response twice. For charge relaxation impose neutrality. A thermally occupied classical mode needs its own justification for electronic degrees of freedom.

### Rules for symbolic learning

Use the user’s idea of a tree of interpretable mechanisms. Each leaf returns an energy. Allow an ion-based selector or a smooth partition of unity. Include derivatives of any composition- or temperature-dependent weights. A discontinuous choice inside a homogeneous phase can manufacture false transitions. Test permutation symmetry, coincident-ion limits, zero-fraction faces and finite dilution potentials.

Study 38 counts eight inherited choices, one scale and one blocking count. Treat **ten adjustable liquid entries** as a hard ceiling. Replace an existing entry for any new adjustable threshold, exponent or coefficient. Publish all discrete choices and trials. Freeze parameters from existing knowledge. No continuous liquid fitting or new simulations. Reconsider a neural selector only after testing a reproducible residual on independent families.

## 09   A feasibility test before symbolic regression

**Hypothesis behind the terms in section 10.** An exchange of preferred neighbors around a shared fluoride could affect the LiF–KF–RbF liquid. The ordering strength should change the relative K and Rb chemical potentials as the LiF fraction changes. It may take a small average energy correction to produce a large change in the slope. Test whether the allowed slope can be achieved at all.

### Turn the 10 K objective into inequalities

For a single proposed local energy shape φ(T,x), let a denote its unknown scale. Define the partial-molar vector uᵢ = φ + ∂ᵢφ − x·∇φ. At fixed feed and T the change in drive for a fixed trial crystal y is a y·u. If a solid response ψ(T,y) of scale c is included, the change is a y·u − c ψ. Use the same scales at every composition to which the term applies.

1. **Upper edge.** Every possible solid composition must have negative drive at the high temperature. Each trial y gives a necessary half-plane in (a,c). A positive drive of a pure solid gives an especially direct constraint independent of mixed-solid coefficients.
2. **Lower edge.** At the low temperature at least one solid must have positive drive. This is a union over potential winners. Enumerate credible competitors. Requiring a single assumed phase gives a conditional test only. Refine composition extrema continuously before rejecting a family.
3. **First melting.** If the feed must be all solid below the window, construct its minimum solid energy and supporting plane s. For a unique differentiable support, every accessible trial liquid x must satisfy x·s ≤ gᴸ(x). At degeneracy seek one valid common support. A test at the feed alone can miss a liquid at another composition.
4. **Curvature.** For a proposed stable liquid, every tangent direction d must give dᵀ(H₀ + a Hφ)d ≥ 0 in the required domain. Include the ideal contribution in H₀. Test scalar projections near dilute faces as well as in the interior.
5. **Interpretation.** Incompatible necessary inequalities reject a shape without fitting it. A nonempty region is only permission for further testing. Check whether independently justified coefficients lie inside it. Do not choose its center by matching experimental labels. If liquid and solid responses cancel along a nearly unconstrained direction, identify a measurement that breaks the degeneracy.

### A pair of numerical challenges

At 723.15 K for 40/32.5/27.5, the original (K,Rb)F drive is +739 J/mol. It must drop by more than this amount to reach the nominal upper target. With the two-contact solid it must drop by about 1,999 J/mol. At 724.15 K for 50/24/26 the leading LiF drive is already −68 J/mol. The same correction has little room to raise that drive. The comparison is conditional on interpreting both reports as upper endpoints.

**Control the attribution.** Compare the unchanged model, liquid-only, solid-only and coupled variants. For each, report the endpoint shift and change in first-solid identity. The nonadditive difference between the joint shift and the two single shifts can arise solely from phase switching. Require the predicted change in an independent activity, partition coefficient or caloric observable before assigning a microscopic cause.

## 10   Two feeds rule out the proposed repair

**Conditional result.** Hold the Study 38 parent, pure references and one of the tested solid models fixed. Let A be ID 523 at (0.40, 0.325, 0.275), 713.15 K. Let B be ID 517 at (0.50, 0.24, 0.26), 714.15 K. Fractions L, K and R denote LiF, KF and RbF. Suppose both observations require final melting within 10 K and a single liquid persists above that temperature. Both feeds must then be liquid at 724.15 K.

### Why the second term seemed promising

The earlier review showed that reweighting f = 6LKR(R−K) cannot move a particular crystal drive at A. At Rb fraction 957/1880 its projection vanishes. The original and two-contact trial drives at 723.15 K are +725.78 and +1988.66 J/mol. A second direction g = 6LKR(L−K−R) changes that projection. Both reviewers asked whether it can do so while preserving B.

### A necessary inequality for any pair of coefficients

Allow increments RT[a(T)f + c(T)g] with arbitrary shared temperature functions. For each quartic p the vector of partial molar contributions per unit scale is u(p) = ∇p − 3p. Choose a K–Rb trial crystal at A with Rb fraction v = 10461/20120, composition y = (0, 1−v, v). Pair it with pure LiF at B, using λ = 2475/2012. For both p = f and p = g, direct substitution gives

    y·u_A(p) + λ u_B,Li(p) = 0.

The weighted sum of the two trial drives is independent of both coefficients. If both feeds are liquid each drive must be nonpositive. The sum is positive.

| K–Rb solid model | A trial | B LiF | Sum at 724.15 K | Zero of sum | Worst error floor |
|---|---:|---:|---:|---:|---:|
| Original | 693.38 | −67.55 | +610.29 | 735.716 K | 21.565 K |
| Two contacts | 1949.72 | −67.55 | +1866.62 | 757.084 K | 42.934 K |

Drives are J/mol of salt. The temperature floor follows by approaching each zero from below, where at least one feed cannot remain a single liquid. Subtract the larger reported temperature. The listed floors round down. Adding competitors keeps the two trials available. Changing their energies or the binary liquid can change the result.

### What the second reviewer checked independently

Three different trial rows also give strictly positive lower bounds on the maximum drive, +217.58 and +770.48 J/mol. These bounds differ because the chosen trials differ. Both calculations agree on rejection. The first reviewer found that one percentage point of composition transfer could break the original certificate in a discrete sensitivity test. This does not establish feasibility. Recompute weights for documented assay uncertainty.

[Earlier scalar test](witness.csv) · [Phase review](reviews/phase-equilibrium.md) · [Molecular review](reviews/molecular-models.md) · [Verified values](review_checks.csv)

## 11   Testing the recommendations

### A fixed replacement for elastic mismatch

The molecular reviewer suggested allowing each neighborhood to relax its own shared distance. This builds on Study 30’s finite populations and Study 36’s spring energy. Use the inherited six contacts, stiffnesses kᵢ, preferred distances dᵢ and shared fraction η = 1/6. For local fractions p define

    C(p) = min over r of ½ Σᵢ pᵢ kᵢ (r−dᵢ)²
    δg(x) = η [ E C(n/6) − C(x) ],     n distributed as Multinomial(6,x).

The minimum of linear functions of p is concave. Hence δg ≤ 0, with zero change in pure limits. With these fixed inputs δH = δg and δCp = 0. The partial molar changes have to be differentiated separately. The population is a random local reference. The calculation does not measure preferential coordination.

I enumerated the local configurations and changed only the coherent term in Study 38, propagating it across all systems. The same historical liquidus solver reproduced every reference error within 0.00001 K. I checked pure limits, a lower-dimensional face per larger chemistry and numerical derivatives. This is a retrospective rejection screen. No continuous stability claim is made for the rejected variant.

| Panel | RMS, K, before → after | Maximum, K | Below 10 K |
|---|---:|---:|---:|
| All 391 | 15.16 → 17.57 | 60.31 → 72.91 | 245 → 228 |
| 302 binary | 13.26 → 14.83 | 53.49 → 50.64 | 204 → 196 |
| 86 ternary | 20.54 → 24.96 | 60.31 → 72.91 | 39 → 31 |
| 3 quaternary | 12.80 → 15.51 | 21.09 → 21.84 | 2 → 1 |
| LiF–KF–RbF | 29.39 → 18.72 | 40.95 → 26.29 | 1 → 1 |
| LiF–RbF | 28.03 → 30.86 | 48.63 → 49.99 | 4 → 0 |
| LiCl–CsCl | 19.25 → 25.62 | 53.49 → 50.64 | 12 → 7 |

**Reject the replacement.** Equal-system RMS rises from 17.97 to 18.19 K. Errors above 40 K rise from 10 to 19. ID 751 was already low and moves another 12.59 K downward. An improvement in one mixture cannot justify a new selector based on that mixture’s identity.

### How much of the exchange signal is geometric?

The phase reviewer proposed holding all 19 computed geometries fixed and replacing Δμ by RT ln(b/x) componentwise in each projection (yⱼ−b)·Δμ. The ideal term alone selects the same leading fixed solid in **13 of 19** cases. Its magnitude exceeds the excess contribution at the full model’s winner in 11. At A, 617.5 of 1694.1 J/mol is ideal and 1076.6 is excess. Thus the large projection merits investigation but cannot identify a new molecular force. This control does not recompute an ideal phase diagram.

[Full test](shell_screen.csv) · [Group summary](shell_summary.csv) · [Individual projections](geometry.csv)

## 12   Which physical interpretation survives?

### Start with the reported event

[ORNL-2548 §3.10](https://moltensalt.org/references/static/downloads/pdf/ORNL-2548.pdf#page=29) presents A as a preliminary eutectic at 440 ± 10 °C. [Vorob’eva et al., pp. 658–660](https://www.socphyschemserb.org/media/publications/physical-chemistry-2021-vol2.pdf#page=320) discuss distinct topologies and conflicting LiRbF₂ assignments. Their alternatives are hypotheses. The [local compilation entry](../mathematical-thermodynamics/overlap36/inputs/rb_phase.csv) for B records Janz 2463, 441 °C, category “other” and no width. Its primary event remains unverified. Keep B in stress tests. The 10 K target and a reported experimental width are separate criteria.

| Assumption | What follows under the stated phase models |
|---|---|
| A produces LiF, LiRbF₂ and (K,Rb)F together | All KF enters the mixed crystal. Mass balance requires its Rb fraction ≤ 11/24. The required RbF potential is at least −762 J/mol relative to pure solid. The two crystals allow at most about −3828 or −5618 J/mol over 703.15–723.15 K. This reaction fails regardless of the liquid. |
| Only the last melting of A and B is required | The two-direction test in section 10 fails. A different cubic, −RT ln(2)·6LKR, gives upper roots 705.12 and 721.28 K with original solids. At their lower edges liquid lies 1350 and 1356 J/mol below the solid minimum. Both upper temperatures can pass while first melting fails. |
| A also has to be fully solid at 703.15 K | Stronger restrictions follow below. No lower endpoint at B is needed. |
| B is an unresolved arrest | The paired numerical exclusions remain stress tests. The individual reaction test at A still applies. Test a two-solid trough and alternative compound equilibria. |

### A measurable consequence for the liquid

All ternary polynomials through degree four that vanish on the binary edges are 6LKR times an affine function on the simplex. At 724.15 K use a 50/50 K–Rb crystal at A and LiF at B. At 703.15 K test two possible liquids, (.45,.30,.25) and (.48,.27,.25), against the all-solid support at A. Positive weights cancel every coefficient of an entropy-only quartic and leave a violation of at least **426.72 or 479.29 J/mol**. Rescaling the upper weights by 703.15/724.15 excludes a temperature-independent energy correction too.

With temperature dependence, Gibbs–Helmholtz requires the correction to liquid enthalpy to reach **+35.37 or +39.72 kJ/mol** at one trial composition somewhere in the interval. These are conditional requirements relative to Study 38, including a possible metastable continuation. Independent thermal evidence would be needed to exclude this route. The values are not measured heats. The phase reviewer’s separate test assumes both feeds are solid at the lower edge. Its entropy bounds use different weights and compositions.

**Decision.** Prioritize phase identity and the binary references. Retain a nonpolynomial response only if it predicts a distinct observable and passes the same necessary inequalities. A failed quartic does not identify a quantum mechanism.

## 13   Work program and stop decisions

**One bounded cycle.** Freeze the historical panel, pure states and reference scores now. Use the two independent reviews as sources of hypotheses. All archive tests remain retrospective.

| Stage | Work and deliverable | Decision before continuing |
|---|---|---|
| **40 · Event audit** | Start with Janz 2463 (517) and ORNL §3.10 (523). Record original source, assay, basis, heating path, endpoint, width, phases and provenance. Repeat for 8, 55, 432–434, 515, 522, 524, 736 and 751. | Publish separate scores for confirmed endpoints, reactions and unresolved events. Keep every original row. If 517 remains ambiguous, retain paired bounds as scenarios only. |
| **41 · Phase feasibility** | Map the LiF–RbF compound and KF–RbF solid solution. Compare a trough with each proposed invariant using support planes and reactant amounts. Recompute the bounds over documented assay ranges. | Stop any incompatible topology. Report which phase or input would have to change. A successful inequality permits further work only. |
| **42 · Binary attribution** | Substitute independently assessed LiF–RbF or KF–RbF liquid terms one at a time in a consistent multicomponent extrapolation. Separately vary documented solid assessments. Carry changes into every inherited system. Include NaF–CsF and protect LiCl–CsCl. | Recompute the certificates. Record changes in active solid, signed drive, phase sequence, RMS and worst error. Reject a replacement if it damages protected curves. Keep the failed shell model frozen. |
| **43 · Conditional model test** | Only for a surviving topology and a distinct thermal prediction, compare parent, liquid-only, solid-only and joint cases. Test both feeds, NaF–KF–RbF, LiF–NaF–RbF and LiF–KF–CsF. | Require both endpoints where known, signed reaction amounts and an independent property. Without a discriminator proceed to methods reporting. |
| **44 · Transfer** | Freeze all rules. Withhold whole source lineages and chemistries. Test halides, FLiNaK + CsF, the quaternary chloride, activity, heat and vapor observations. | Apply section 14. Report each excluded record and each severe miss. Any unstable single-phase branch requires a phase split or rejection. |
| **45 · Synthesis** | Archive assumptions, data maps, inequality weights, derivative tests, errors and proposed measurements. Write the phase-feasibility study. | Reserve predictive claims for genuinely unseen evidence. |

**First milestone.** Deliver a decision table for the two feeds with columns for reaction, evidence, admissible solid set, required inputs and the inequality that passes or fails. This is achievable without new experiments.

### Strong comparators

Run the project’s SP implementation and Study 38 on every common case. Retain the worst-case Study 38 alternative and Study 39 solid challenger. Where available, add a documented assessed database using its own phases, then compare on harmonized assumptions when possible. Label inherited calibration overlap. An assessed curve is a useful comparator and cannot serve as independent experimental truth.

## 14   Acceptance, uncertainty and evidence

### Preserve the original goal

**Final target.** Strictly below 10 K on every qualified nominal temperature, with all exclusions and the full historical record reported. A universally successful single-valued curve on the current ledger is mathematically impossible. At 75 mol% CsF, the two LiF–CsF centers differ by 31.1 K. Their widths leave an unavoidable 12.8 K maximum distance even to the intervals. Use assay or protocol evidence to resolve the conflict. Never drop a source because a model misses it.

**Proposed advancement rule.** On a fixed, common, withheld panel require lower maximum absolute error, no increase in equal-system RMS, and no loss in the count of fully passing systems. Also report point RMS, largest three errors from distinct chemistries, errors above 40 K, pass counts, coverage and the full error curve. A single new severe miss blocks promotion pending a scientific explanation. When smaller errors trade places within documented uncertainty, keep the simpler equation. This is a proposed research decision. The uncertainty test remains separate.

### Prevent the test from adapting to the model

- Track publication, original data lineage, batch, assay, mole or mass basis, temperature scale, phase labels, heating or cooling, rate, pure state, uncertainty type and common reference. Keep source tables linked to raw images and transformation formulas.
- Assign endpoint and evidence quality before scoring. Separate direct endpoints, named reactions, unresolved arrests, diagram markers and assessed predictions. Score supported records on common IDs and report excluded counts. For missing uncertainties, quote raw errors. For reported half-width u also report max(0, |error| − u). Preserve asymmetric intervals.
- Keep numerical uncertainty, correlated experimental errors, digitization and alternative event assignments separate. Vary a shared composition or temperature offset jointly for its series. Use independent source clusters for resampling only when enough exist. A sensitivity grid is not a probability distribution.
- Split by source family before model selection. Rerun selection inside training sets. Report leave-one-chemistry, leave-one-cation and halide transfer separately. With only two halides and three quaternary records these remain stress tests. The archive has already influenced model design. Freeze an untouched future source before claiming prospective prediction.
- Verify Euler and Gibbs–Duhem relations, partial derivatives, heat-capacity consistency, positive total heat capacity on stable branches and phase mass balance. Check tangent-plane stability on and between faces. A real spinodal requires convex-envelope treatment. Test for multiple freezing roots and unphysical oscillations without suppressing a legitimate kink at a change of primary solid.

Study 38 matched 43 of 45 resolved slopes but only two of three resolved bends. It met **one of 15** reported widths. Grouped reselection left one chemistry out at a time and returned 23.49 K RMS on 89 records versus 20.33 K on the development panel. These limitations require separate reporting even if a new nominal score improves.

## 15   Evidence that would change the decision

**First use published data and archived traces.** The mathematical work can proceed while these observations are sought. If independent data remain scarce, report the smallest measurement that could invalidate each surviving hypothesis.

| Priority | Observation | What would change |
|---|---|---|
| 1 | Both endpoints and first-solid identity for LiF–KF–RbF at 40/32.5/27.5 and 50/24/26 mol%. | Distinguish the predicted 41 K upper shift in one feed and essentially zero shift in the other. Determine whether either reported event is a eutectic. |
| 2 | Equimolar solid KF–RbF enthalpy of mixing at a documented temperature and common reference. | Distinguish +0.625 from −3.08 kJ/mol. A positive value with adequate precision would disfavor the proposed ordering strength. |
| 3 | NaF–KF–RbF at 21 mol% NaF, KF at 3, 5 and 7 mol%, balance RbF. Identify number and compositions of solids. | Original solidus falls from 905.0 to 896.8 K while liquidus falls from 965.8 to 946.0 K. Test the two-solid trough and Na substitution. |
| 4 | Last melting along NaF–KF–CsF panel 10a at 18–26 mol% NaF and matched lower events. Recheck the LiF–KF–CsF 8a direction. | Resolve the largest low prediction and both remaining slope failures. |
| 5 | For FLiNaK with added CsF, match preparation and protocol at 2.93, 4.3 and 10 mol%. Recheck the 900 K vapor convention. | Separate the effect of composition from heating versus cooling. The earlier 19 successful pressure/temperature variants each worsened chloride transfer. |
| 6 | Common-reference LiF–KF enthalpy near 9.71 mol% LiF at 1121, 1176 and 1360 K. | Compare the middle point with interpolation of the two outer values. A shared zero and linear reference cancel, isolating temperature curvature. |

### Publication strategy

**Paper A, pursue first.** Feasibility of reported freezing events under competing solid and liquid models. Center the paper on explicit assumptions, counterexamples, the interval diagnostic, independently reproduced bounds and experimental discrimination. Verify priority against the literature and include a contemporary assessed comparator where possible. An impossibility proof within a declared class is valuable even when a broader model survives.

**Paper B, conditional.** Ion-feature symbolic thermodynamics for common-halide melts. Require a locked evaluation with new source evidence, successful derivative and stability checks, and a credible comparison to assessed models. The current evidence does not establish design-grade properties or transfer to reactor salt mixtures.

**Stopping rule.** The first replacement has failed. If the event audit and independently supported binary changes reveal no distinguishable mechanism, finish the methods study and archive the failed predictions. Reopen model expansion only when a new observation differentiates mechanisms. Keep Codex as a tool for generating counterexamples, checking algebra and preserving provenance. Scientific claims remain tied to data and thermodynamic tests.
