# Independent review of molecular models for molten halides

AI referee · statistical thermodynamics and electronic response · 17 December 2026

**Recommendation.** Keep Study 38 as a retrospective control. Remove the planned two-term exchange repair from the candidate list under the nominal endpoint assumptions. A new calculation below rejects it even with unrestricted temperature dependence. A second calculation puts an enthalpy requirement on a much wider family. The most informative next modeling test is an independently specified **binary asymmetry** that changes both liquid composition derivatives and calorimetry. First verify the historical events.

## What survives the previous searches

- [28](../../mathematical-thermodynamics/entropy_transfer/README.md) and [29](../../mathematical-thermodynamics/statistical_network/README.md) show why an invariant is a weak target by itself. A model reaching 8.19 K peak error on seven invariants missed an upper marker by 86.55 K. Their inequalities suggest checking feasibility before selection.
- [30](../../mathematical-thermodynamics/fluoride_competition/README.md) and [31](../../mathematical-thermodynamics/melting_events/README.md) constrain electronic explanations through pressure, event identity and liquid amount. The performance of [32](../../mathematical-thermodynamics/symbolic_faces/README.md) through [34](../../mathematical-thermodynamics/hierarchical_response/README.md) depended on composition conventions or which systems were protected. [35](../../mathematical-thermodynamics/cation_ladder/README.md) lost the omitted-pair advantage on halide transfer.
- [36](../../mathematical-thermodynamics/overlap36/theory.md) distinguishes an effective overlap count from coordination. [37](../../mathematical-thermodynamics/liquidus37/README.md) recovered a useful reaction sequence. [38](../../mathematical-thermodynamics/exchange38/README.md) passes 39/86 ternary temperatures against 22/86 for SP, but only 204/302 binary temperatures against 234/302. The 302 binary predictions equal V12 by construction. The aggregate RMS conceals this split. [39](../../mathematical-thermodynamics/solids39/README.md) demonstrated the danger of selecting on one end of an interval.
- The V12 overlap and Study 38 corrections both have the form RT times a temperature-independent function of composition. Their added enthalpy and heat capacity are exactly zero there. Fitting phase positions with a polarization descriptor cannot identify electronic charge transfer. The factor 6LKR is the independent-draw probability for three unlike cations. A correlated shared shell needs a joint probability law before that factor can be interpreted as a measured cluster fraction.

## Independent test of the next proposed liquid terms

Use the Study 38 bridge, inherited standard states and either the regular or the Study 39 two-contact K–Rb crystal, holding every other phase fixed. Let L, K and R denote mole fractions of LiF, KF and RbF. Assume normal equilibrium melting, a homogeneous liquid above the last melting event and the printed feeds. These are **conditional** tests of the [paired records](../records.csv). The [input for 517](../../mathematical-thermodynamics/overlap36/inputs/rb_phase.csv) has category “other” and no recorded width. The [input for 523](../../mathematical-thermodynamics/overlap36/inputs/ternary.csv) says eutectic and gives a 10 K width. Verify the [source history](../../mathematical-thermodynamics/overlap36/sources.md) before treating either endpoint as certain. The calculations apply the strict nominal target separately from experimental uncertainty.

### Two upper events rule out both proposed directions together

Feed 523 is (.4,.325,.275), 713.15 K. Feed 517 is (.5,.24,.26), 714.15 K. If both temperatures describe complete melting within 10 K, at h = 724.15 K both feeds must be liquid. A crystal of composition y has drive y·μᴸ − gˢ(y), necessarily nonpositive. Set

    Δg/(RT) = 6LKR [a(T)(R−K) + c(T)(L−K−R)].

Here a is an increment on the existing exchange scale. For a homogeneous quartic f, the partial-molar contribution divided by RT is ∂ᵢf − 3f. The table gives the constant and the two coefficients of each trial drive in J/mol. Numbers are rounded.

| Trial at h | Regular | Two-contact | a | c |
|---|---:|---:|---:|---:|
| 523, K–Rb crystal with Rb fraction 957/1880 | 702.320 | 1961.828 | 0 | −1384.914 |
| 517, pure LiF | −67.552 | −67.552 | −22.542 | 1127.116 |
| 517, pure RbF | −4948.797 | −4948.797 | 1146.190 | −1127.116 |

Solve for normalized positive row weights annihilating both columns. They are approximately (.43897693,.55020215,.01082092). Thus the largest drive is at least **217.58 or 770.48 J/mol**, respectively. Each coefficient can be an arbitrary function of temperature because both tests use the same h. Neither the identity of the winning crystal nor continuous parameter fitting enters this argument.

### Adding first melting restricts every quartic that preserves binary limits

Assume additionally that 523 must be all solid at l = 703.15 K. On the simplex, every polynomial of degree at most four vanishing on all three edges contains LKR and an affine remainder. Since L+K+R = 1 the whole class takes the form Δg/(RT) = 6LKR θ·x. Initially take θ constant.

At l the all-solid support plane s touches pure LiF and the K–Rb solution at Rb fraction 11/24. Their proportions are .4 and .6. The solid solution is convex here and the LiRbF₂ competitor lies above the plane for both solid models. For an infinitesimal amount of trial liquid x, the remaining solid adjusts its K/Rb ratio. The dry state requires x·s − gᴸ(x) ≤ 0. The first two rows below are upper drives and the last two are these dry-state residuals, all in J/mol.

| Constraint | Regular | Two-contact | θLi | θK | θRb |
|---|---:|---:|---:|---:|---:|
| 523 at h, equimolar K–Rb crystal | 708.020 | 1968.352 | 184.240 | 795.439 | 772.409 |
| 517 at h, pure LiF | −67.552 | −67.552 | 563.558 | −270.508 | −293.050 |
| 523 at l, x = (.45,.30,.25) | 613.376 | −106.775 | −532.745 | −355.164 | −295.970 |
| 523 at l, x = (.48,.27,.25) | 611.572 | −81.315 | −545.531 | −306.861 | −284.131 |

The positive weights (.2727328451,.3112035747,.1052826365,.3107809437) cancel all three columns. The maximum residual is at least **426.72 or 479.30 J/mol**. No entropy-only correction in this polynomial class can satisfy the three endpoint requirements.

Allow temperature dependence. With a quartic correction at h, the weighted residual becomes the previous bound B plus

    Σⱼ₌₃,₄ wⱼ [(l/h) Δg(xⱼ,h) − Δg(xⱼ,l)]
      = −l Σⱼ₌₃,₄ wⱼ ∫ₗʰ ΔH(xⱼ,T) dT/T².

By Gibbs–Helmholtz, the correction to the liquid enthalpy must reach at least Bh / [(h−l)(w₃+w₄)] at one of these compositions somewhere over the interval. This is **+35.37 or +39.72 kJ/mol** relative to the bridge. The calculation assumes a differentiable liquid continuation. The lower edge can probe a metastable liquid. An independent upper bound on the enthalpy correction over that range would test this escape route. These figures are requirements, never estimates of measured heats. If only 517 is assumed dry at 704.15 K instead, replacing the support by its yRb = .52 tangent yields +37.65 or +41.95 kJ/mol.

Both results depend on the printed compositions and the specified solids and liquid parent. Changing the binary liquid, rejecting a final-melting assignment, changing a competing crystal or using nonpolynomial composition dependence can change the conclusion. A positive weighted bound has units of energy and gives no direct temperature error.

## Next decision and tests

1. Audit the event labels and mole-fraction axes of 517, 523 and LiF–RbF. Recompute the weights across documented composition and reference ranges. Require positivity of the weights and the bound throughout any range claimed. Publish unresolved scenarios side by side.
2. Compare the [existing shared harmonic mode](../../mathematical-thermodynamics/overlap36/theory.md) with one **replacement** that evaluates the mismatch in actual local neighbor compositions. For a binary with fraction p of i, let C(p) = p(1−p)kᵢkⱼ(dᵢ−dⱼ)² / [2(pkᵢ+(1−p)kⱼ)]. Replace only the coherent contribution C(p) by the binomial mean of C(m/z) for m drawn from Binomial(z,p), with inherited z. Use existing ion stiffnesses and no amplitude adjustment. Generalize consistently by multinomial averaging the same minimized spring energy over compositions in every larger liquid. Preserve the original sharing fraction. Check the implementation for overlap with earlier discrete variants before counting a new model. The test compares a coherent bulk distance with a locally shared distance. Because C is concave, the correction lowers g, and constant stiffnesses predict an equal change in H and zero change in Cp. Reject promptly if the **partial** shifts have the wrong sign at the critical markers or an inherited enthalpy bound already rules it out. Compare against unchanged V12 and the assessed binary control. There is no presumption this model wins.
3. Withhold a new electronic branch unless its energy and thermal signature can be specified independently. An induced electronic coordinate minimizes κq²/2−Fq for κ>0. Integrating the coordinate as a thermally populated classical oscillator adds an entropy assumption that requires independent justification for an electronic mode. Subtract any induction already represented, enforce charge conservation for charge redistribution, and require a discriminating activity or enthalpy prediction. Check stability after eliminating the coordinate.
4. Keep the eight inherited liquid choices, unit scale and blocking count as the full ten-entry budget. Record the 200 screened combinations, 36 sampled-instability failures, gate choices and descriptor provenance separately. Explicitly freeze every numeric threshold or charge it to a vacated slot. Rerun candidate selection by source lineage and chemistry, including binary parents. Report halide transfer separately. The historical 89-point chemistry-held RMS of 23.49 K against 20.33 K in development and one of 15 widths met justify a prospective holdout.
5. Promote only with improved withheld maximum, no increase in equal-chemistry RMS, no fewer fully passing systems, no new errors above 40 K, and preserved resolved slopes and reaction order. Report individual widths, worst three distinct chemistries and all <10 K counts. Check Gibbs–Duhem, positive total Cp, limiting partial potentials, convexity between samples and phase mass balance. Stop expanding the tree if the binary replacement fails these tests. Retain the conditional exclusions as the primary result.

## Reproduce the two calculations

Run the following Python block from [solids39](../../mathematical-thermodynamics/solids39/) using the archived [equilibrium functions](../../mathematical-thermodynamics/solids39/equilibrium.py). It uses the fixed model and solves small linear systems for the cancelling weights. No simulations or liquid parameter estimates enter.

```python
import numpy as np
from equilibrium import MODEL, R, DATA, drives, states

h = 724.15
def check(W, dry):
    def mixing(v, t):
        z = v*(1-v)
        c = 16*R*np.log(1.5)*(t-1098) if W == "collective" else 0
        g = R*t*(v*np.log(v)+(1-v)*np.log1p(-v)) + 2500*z + c*z*z
        gp = R*t*np.log(v/(1-v)) + (1-2*v)*(2500+2*c*z)
        return g, gp

    def upper(i, y):
        x = np.array(DATA[i].x)
        d = drives("LKR", "F", MODEL("LKR", "F", x, h), h)
        g = mixing(y[2], h)[0] if 0 < y[2] < 1 else 0
        U = R*h*6*x.prod()*(np.eye(3) + np.outer(1/x-3, x))
        return y @ [d[k] for k in "LKR"] - g, y @ U

    def bound(rows, basis):
        d, A = map(np.array, zip(*rows))
        M = A @ basis
        w = np.linalg.solve(np.vstack([M.T, np.ones(len(d))]), np.eye(len(d))[-1])
        assert min(w) > 0 and max(abs(w @ M)) < 1e-8
        return w, w @ d

    Li, K, Rb = np.eye(3)
    if dry is None:
        v = 957/1880
        rows = [upper(523, (1-v)*K+v*Rb), upper(517, Li), upper(517, Rb)]
        return bound(rows, np.array([[0,1],[-1,-1],[1,-1]]))
    b = np.array(DATA[dry].x)
    l = DATA[dry].t-10
    v = b[2]/sum(b[1:])
    g, gp = mixing(v, l)
    d = drives("LKR", "F", np.zeros(3), l)
    s = np.array([-d[k] for k in "LKR"]) + [0, g-v*gp, g+(1-v)*gp]
    assert max(a for a, y in states("LKR", "F", s, l, W).values()) < 1e-7
    rows = [upper(523, (K+Rb)/2), upper(517, Li)]
    for x in np.array([[.45,.30,.25],[.48,.27,.25]]):
        rows.append((x @ (s-MODEL("LKR", "F", x, l)), -R*l*6*x.prod()*x))
    w, B = bound(rows, np.eye(3))
    return w, B, B*h/((h-l)*sum(w[2:]))/1000

for W in (2500., "collective"):
    for dry in (None, 523, 517):
        print(W, dry, check(W, dry))
```
