# Study 39 · Can the solid phases explain the large temperature errors?

**Keep Study 38 for the liquidus.** A hypothesis about correlated K–Rb contacts in the crystal brings three calculated solidus temperatures within 8.1 K of historical reports. It makes the largest nominal liquidus error worse by 22.1 K. The reports identify eutectics, where the solidus and liquidus should coincide at the eutectic composition. Predicting only the lower endpoint correctly leaves the reaction and composition unresolved.

[Two-page comparison](freezing.pdf) · [All 391 observations](results/floor.csv) · [Endpoint calculations](results/events.csv) · [Matched model comparison](results/combined.csv) · [Source ledger](../overlap36/sources.md)

![Three thermal intervals and predicted fraction of liquid in NaF–KF–RbF](freezing.png)

## What was held fixed

The liquid is Study 38's V12 with bridge_b5 throughout. All calculations use the inherited pure references. We added no liquid coefficients, fitted no continuous parameters and ran no molecular simulations. We compared alternative **solid** models after seeing the historical results. These are exploratory tests.

At the reported bulk composition, the liquidus is where the first solid appears on equilibrium cooling. The solidus is where the last liquid disappears. The solidus is also the onset of equilibrium melting on heating. An experimental thermal signal can be displaced by detection thresholds, reaction kinetics or composition. A true eutectic assignment further requires phase coexistence, a reaction with nonnegative product amounts and matching liquid composition. We retained the historical labels and original scoring.

### Three preliminary fluoride diagrams

[ORNL-2548 §§3.9–3.11](https://digital.library.unt.edu/ark%3A/67531/metadc1016322/m2/1/high_res_d/4234144.pdf#page=32) gives ±10 K on each value. Fractions are mol% in the order shown. All temperatures are in K. The last pair of columns uses the new two-contact solid.

| Feed | Report | Original solidus | Original liquidus | New solidus | New liquidus |
|---|---:|---:|---:|---:|---:|
| LiF–NaF–RbF 42/6/52 | 703.15 | 706.52 | 727.03 | 706.52 | 727.03 |
| LiF–KF–RbF 40/32.5/27.5 | 713.15 | 675.47 | 754.10 | 705.38 | 795.53 |
| NaF–KF–RbF 21/5/74 | 894.15 | 899.98 | 954.27 | 902.18 | 954.41 |

| Same targets, different physical questions | Original RMS / peak, K | New RMS / peak, K | Count below 10 K, original → new |
|---|---:|---:|---:|
| Three reports versus calculated solidus | 22.10 / 37.68 | 6.74 / 8.03 | 2 → 3 |
| Three reports versus calculated liquidus | 44.20 / 60.12 | 60.52 / 82.38 | 0 → 0 |
| Ten KF–RbF liquidus records | 11.35 / 24.85 | 13.13 / 27.73 | 5 → 4 |
| All 13 affected nominal liquidus records | 22.58 / 60.12 | 30.63 / 82.38 | 6 → 5 |
| All 391 nominal liquidus records | 15.16 / 60.31 | 15.62 / 82.38 | 245 → 244 |

Only two of the three solidus predictions change. LiF–NaF–RbF has no K. The [13 affected records](results/transfer.csv) include a second LiF–KF–RbF composition, 50/24/26. Its new solidus is 706.61 K and its liquidus is 721.28 K, on opposite sides of 714.15 K. Both endpoints are within 10 K there. The phase identity of a historical signal cannot be selected by minimizing the error.

## What mixed solids cannot fix

At any nominal input the liquid can lower its free energy by precipitating any pure solid whose precipitation drive is positive. Keeping all pure phases available sets a lower bound on the liquidus, regardless of the mixed-solid description. For each point we calculated the pure-only crossing and took the positive part of its difference from the report.

* At least **51 of 391** nominal errors must reach 10 K or more under this liquid and these pure standards. There are 31 binary and 20 larger-mixture cases. The componentwise lower bounds have RMS 9.10 K and maximum 53.49 K. This RMS is an optimistic bound and may be unattainable.
* The maximum comes from LiCl–CsCl at 59.5/40.5 mol%. For NaF–KF–RbF the pure RbF crossing alone is 947.37 K, 53.22 K high. Even allowing the full ±10 K experimental width leaves 43.22 K. Four of the 15 records with widths retain gaps above 10 K after giving that allowance.
* [All 19 tabulated larger mixtures](results/events.csv) give 24.41 / 60.12 K RMS / peak against the original liquidus. Treating every value as a solidus gives 49.84 / 124.17 K. The endpoint matters in both directions.

## A testable cooling path for NaF–KF–RbF

At 21/5/74 the original model predicts the following sequence, with all amounts in moles of salt formula units.

| Temperature, K | Change | Liquid fraction |
|---|---|---:|
| 954.27 | A (K,Rb)F solid containing 97.90 mol% RbF first appears | 1 at the limit |
| 906.15 | NaF begins to precipitate as well | 0.672 |
| 899.98 | Remaining liquid disappears, leaving 21% NaF phase and 79% mixed solid | 0 |

Two thirds of the liquid inventory freezes in the last 6.17 K. The final liquid composition is 31.13/7.82/61.05, substantially displaced from the feed. The model predicts a **two-solid freezing interval**. It could give a concentrated thermal signal near the historical value. Heat flow, instrument response and the original observation have not been reconstructed.

There are also two other [special points](results/critical.csv) on the calculated [coexistence line](results/trough.csv). At 890.88 K the liquid lies on the segment between the two product compositions, at 32.06/17.68/50.25. The temperature has a local minimum there. At 931.14 K a third solid joins at 37.49/55.30/7.21. The signed amounts of NaF, K-rich (Na,K)F and (K,Rb)F per mole of liquid are +0.423, −1.168 and +1.745. The negative coefficient identifies a transition that consumes K-rich (Na,K)F. Neither point has the historical feed composition. This is consistent with the [Study 38 exclusion](../exchange38/solid_bound.md).

[Yin et al., Table 5 and Fig. 7](https://www.halide-crylink.com/wp-content/uploads/2020/06/10-Thermodynamic-description-for-the-NaF-KF-RbF-ZnF2-system.pdf#page=6) also predict a transition near the K-rich side. Reordered to Na/K/Rb, their reported calculation is 35.71/56.98/7.31 at 961.18 K. Our result is 30.04 K lower. This is a comparison between calculations with some common underlying evidence.

### Can Na enter the Rb-rich solid?

A separate test allows a fraction u of non-Rb sites to be Na, with v the Rb fraction and h(u) = u ln u + (1−u) ln(1−u). In J/mol relative to pure solids,

    g = RT h(v) + 2500 v(1−v) + (1−v)[RT h(u) + 24770 u]
    y = ((1−v)u, (1−v)(1−u), v),    0 ≤ u ≤ 0.05.

The inherited Na substitution penalty and cap preserve the Na–K edge. The K–Rb edge has u = 0 and the Na–Rb edge permits no interior composition of this phase. Optimizing u first and v second gives the exact support of this candidate. The predicted endpoints become 902.94 and 955.73 K. At the solidus, Na reaches 0.332 mol% of the mixed crystal, exactly at the conditional cap. The value is assumption-sensitive. The [two cooling paths](results/paths.csv) provide a small measurable difference. This hypothesis stays separate from the two-contact energy below.

## A thermodynamic constraint on LiF–KF–RbF

The original liquid fraction at 713.15 K is [91.53%](results/LKR.csv). A constant interaction W of −2.5 kJ/mol brings the calculated solidus to 704.19 K, yet increases KF–RbF liquidus RMS to 52.56 K and peak to 72.96 K. [Seven W trials](results/sensitivity.csv) motivated a stronger test.

**Conditional result.** Keep the Study 38 liquid, pure solids and LiRbF₂ compound fixed. Allow any K–Rb solid of the form RT h(v) + E(v) with arbitrary temperature-independent excess energy. This includes multiple branches and phase separation. No fully solid mixture at 703.15 K can then satisfy the nine nominal binary liquidus upper constraints described below. Assume ordinary equilibrium freezing without reentrant melting. This prevents reaching the low edge of the historical solidus interval from the solid side. A new Li-containing phase, nonideal entropy, changed liquid or reference data can change the conclusion.

1. Take each of the nine KF–RbF upper markers from [Sangster and Pelton, Fig. 8](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=11), IDs 450–458. Set Hᵢ to its nominal temperature plus 10 K. The 10 K here is the project's target. Plotting precision is separate. If the binary liquidus meets the target, the homogeneous liquid must be stable against every allowed solid at Hᵢ.
2. Let dᵢ be the two liquid chemical potentials relative to pure solids at Hᵢ and y = (1−v,v). Stability gives gₛ(y,Hᵢ) ≥ y·dᵢ. Since E cancels between temperatures, every allowed solid at T = 703.15 K satisfies

       gₛ(y,T) ≥ y·dᵢ + R(T−Hᵢ) h(v).

3. Each right-hand side is concave in v. Its smaller endpoint value bounds it below throughout each interval. Take the strongest of the nine endpoint bounds separately on 100 intervals, then the weakest across intervals. This covers the continuum, including phase splitting. The K–Rb lower bound is −3459.26 J/mol. LiRbF₂ gives −508.07 J per mole of RbF relative to its pure solids. Pure LiF adds zero. Every completely solid assemblage therefore costs at least 0.60 × (−3459.26) = −2075.56 J/mol of feed.
4. A homogeneous liquid of the feed composition has −2527.88 J/mol on the same scale. That admissible state lies **452.32 J/mol below the bound for every fully solid state**. A still lower partially molten state would strengthen the conclusion. Dropping any single marker leaves at least 363.60 J/mol. Even allowing all nine upper temperatures to move up by 40 K leaves 31.76 J/mol. These are deterministic stress tests of nominal compositions. Arithmetic uses double precision.

[Binary chemical potentials](results/planes.csv) · [Interval bounds](results/intervals.csv) · [All stress cases](results/bound.csv)

The existing liquid and solids already miss some binary targets. This calculation constrains hypothetical replacements that would meet them. If only a temperature-dependent solid excess is introduced, at least one composition would need an average excess entropy of mixing at or below approximately −1.77 J/mol/K over a relevant temperature span to escape this bound. This necessary condition alone does not determine the solid.

## A hypothesis based on two unlike contacts

Let q = v(1−v). A randomly drawn pair is unlike with probability 2q. Two independent unlike pairs have probability proportional to q². The hypothesis is that a rearrangement requiring both contacts lowers enthalpy and reduces accessible configurations. Test the molar mixing energy

    gₛ = RT h(v) + 2500 q + R ln(ρ) (T−1098 K) (4q)ⁿ.

1098 K is the mean of the inherited KF and RbF melting anchors. The factor 4 normalizes each contact weight at equimolar composition. We screened n = 1 with six discrete ratios and explored n = 2, ρ = 1.5 after examining those results. This choice is empirical. It represents no measured ordering or electronic state. At equimolar composition the latter predicts a mixing enthalpy of −3.08 kJ/mol and excess entropy of −3.37 J/mol/K. The original predicts +0.625 kJ/mol and zero excess entropy. A direct solid mixing enthalpy near equal KF and RbF fractions would strongly discriminate the two.

For n = 2, the curvature multiplied by q is RT − 5000q + 32R ln(ρ)(T−1098)(q−6q²). It is positive throughout 450–1550 K, verified at both endpoint temperatures by minimizing the quadratic over 0 ≤ q ≤ 1/4. This changes binary solid energies and leaves pure anchors intact. The predicted upper-temperature errors and opposite signs of mixing enthalpy justify withholding adoption. [Entropy trials](results/entropy.csv).

## Checks and next decisions

* [Dixon et al.](https://doi.org/10.1016/j.molliq.2024.125056) give separate lower and upper information. The nine lower Fig. 10 markers have a nominal RMS of 7.51 K and maximum 11.91 K, with five below 10 K. They are correlated readings. The [Table S5](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx) lower temperature at LiF–NaF–CsF 45.6/14/40.4 is reproduced to +1.31 K. At the same feed the upper error is +24.82 K. The [INL Table 1](https://inldigitallibrary.inl.gov/content/uploads/50/2026/04/Sort_111146.pdf#page=12) zero-rate onset for FLiNaK + 10 wt% CsF is missed by −21.19 K. See [lower checks](results/lower.csv).
* The solidus solver maximizes the chemical-potential plane under every solid Gibbs energy, adding the most violated composition of each solid until the support gap is below 0.00002 J/mol. It solves for the liquid touching this plane and refines the equilibrium equations together with mass balance. It checks precipitation drives and brackets the endpoint by ±0.1 K. A local liquid stationarity solve assumes a single stable liquid. [2,160 additional curvature tests](results/curvature.csv) across the three RbF ternaries and the two NaF–KF–RbF paths found positive curvature. Sampling cannot certify global liquid convexity. The solid model includes only the specified competing phases.
* For a direct test, keep NaF at 21 mol% and vary KF from 3 to 7 mol%, balancing with RbF. The original solidus moves from 904.99 to 896.84 K, while the liquidus moves from 965.77 to 946.00 K. Record first melting and last-solid disappearance separately and determine which solids coexist. [Predictions](results/predictions.csv) include the Na substitution alternative.
* For the next mathematical development, keep both endpoints in the objective. Reject any liquid correction that fails the pure-solid threshold or violates binary constraints. Focus on the exchange chemical potentials of Li versus K/Rb at 40–50 mol% LiF. To recover a narrow freezing interval, test whether the liquid model can change the partitioning between solid and liquid.

## Reproduction

Extract the archive. Python 3.13.11 was used. From its root run

```bash
sha256sum --check --quiet SHA256SUMS
python -m pip install -r overlap36/requirements.txt
bash solids39/reproduce.sh
```

The archive includes the required prior-study files and frozen inputs. The scripts regenerate the CSVs, figure and two-page PDF. Numerical and rendering details may differ across library versions. The data use L, N, K, R and C for Li, Na, K, Rb and Cs. Anion identity is recorded separately.
