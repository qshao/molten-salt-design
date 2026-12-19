# Study 38 · Which ions need different terms in a molten salt?

**Continue with a shared Gibbs energy and distinct local mechanisms.** Ionic size, elastic strain and polarization select a term for each group of three cations. The same group keeps its term when another salt is added. In retrospective comparisons, this improved both RMS and maximum error. Transfer to unseen chemistries remains uncertain.

The strongest theoretical result concerns the **solids**. Under the current phase assignment, no liquid correction can recover the reported NaF–KF–RbF eutectic with a broad family of convex K–Rb solid solutions. See the [derivation and assumptions](solid_bound.md). This affects the interpretation of one of our worst errors.

[Figures](study38.pdf) · [All predictions](results/predictions.csv) · [System scores](results/systems.csv) · [Full screen](results/screen.csv) · [Data provenance](../overlap36/sources.md)

![RMS and maximum errors for the 14 ternary and quaternary systems](compare.png)

## Decision against the 10 K target

A pass requires absolute error **strictly below 10 K** at the reported composition. Compute the upper freezing crossing against the same competing solids throughout. Equal-system RMS is the square root of the mean of the individual system mean squared errors. Each chemistry then has equal weight regardless of how many markers it supplies.

| Model | Point RMS, K | Equal-system RMS, K | Maximum, K | Passes of 391 | Entire systems passing of 34 |
|---|---:|---:|---:|---:|---:|
| SP binary assessment with symmetric extension | 18.26 | 29.22 | 97.94 | 256 | 6 |
| V12 parent | 16.87 | 20.73 | 76.35 | 228 | 6 |
| JV12 parent | 16.69 | 20.60 | 73.74 | 224 | 7 |
| Study 37 selective exchange | 15.89 | 20.35 | 76.35 | 237 | 6 |
| **Study 38, one blocked state** | **15.16** | **17.97** | **60.31** | **245** | **8** |
| Study 38, two blocked states | 15.19 | 17.91 | 59.38 | 243 | 8 |

The SP comparison is the inherited [Sangster–Pelton](https://doi.org/10.1063/1.555803) implementation in the [prior ledger](../liquidus37/results/ledger.csv). It retains higher point coverage. The named Study 38 candidate is V12 with bridge_b5 in the screen and bridge in the detailed audit. It has the most passes among the 164 candidates that passed curvature screening. The alternative bridge4 uses bridge_b4. It improves the peak by 0.93 K but worsens the NaF–KF–CsF fixed-composition error at 24/21/55 mol% from +24.85 to +46.49 K. The best point RMS in the wider screen was 14.90 K with JV12 and bridge_c21, with only 230 passes. The lowest peak was 59.32 K. These comparisons include model selection.

| Observations | Count | Study 37 RMS / maximum, K | Study 38 RMS / maximum, K | Study 38 passes |
|---|---:|---:|---:|---:|
| Two cations | 302 | 13.26 / 53.49 | 13.26 / 53.49 | 204 |
| Three cations | 86 | 22.86 / 76.35 | 20.54 / 60.31 | 39 |
| Four cations | 3 | 15.09 / 22.16 | 12.80 / 21.09 | 2 |
| Three or four cations | 89 | 22.64 / 76.35 | 20.33 / 60.31 | 41 |

Two four-cation records follow the same FLiNaK + CsF path. The third, LiCl–NaCl–KCl–RbCl, misses by −21.09 K. Three points cannot establish better behavior with increasing complexity. Of 86 ternary records, 70 are diagram markers from eight selected sections. The scores describe this historical collection. Several sources overlap.

**There are two distinct obstacles to a universal 10 K claim.**

* The 302 binary predictions are unchanged by construction. In particular the LiCl–CsCl discrepancy of +53.49 K persists. At 75 mol% CsF, [Lipkina, Table 5.2](https://hdl.handle.net/10155/1220) and [Dixon, Table S3](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx) give 871.3 ± 2.5 and 840.2 ± 3.0 K at the same nominal LiF–CsF input. Any single prediction misses at least one center by 15.55 K or one interval by 12.80 K. Preserve both measurements and examine composition and protocol.
* The geometry of the proposed solid products rules out one reported ternary reaction under explicit assumptions. The [solid proof](solid_bound.md) excludes ideal mixing plus **any** globally convex total K–Rb mixing energy with polynomial excess through degree 11 at the printed composition over the reported ±10 K. The result depends on pure NaF and the inherited K-rich Na–K solid. It does not put a 60 K lower bound on a liquidus residual. Observation 524 remains in every score.

## A physical hypothesis for choosing the term

Start with the [Study 36](../overlap36/theory.md) V12 overlapping coordination model. The hypothesis is that a shared halide environment can lose configurations, relax collectively, or favor repeating one cation over another. Which response dominates depends on elastic mismatch and electronic polarizability. The model is a statistical approximation with an empirical decision tree. It provides no direct evidence of quantum charge transfer, discrete cluster populations or literal numbers of configurations.

For every unordered triple, sort the cations by increasing ion–halide contact distance and use indices 0, 1, 2 within it. Use **total** mole fractions. The following single expression applies to every chemistry.

    g = g_V12 + RT f
    f = Σ_triples 6 x₀ x₁ x₂ Φ
    Δμᵢ/(RT) = f + ∂ᵢf − Σⱼ xⱼ ∂ⱼf

The prefactor counts permutations of three different ions under independent sampling. Another draw gives a signed difference in probabilities for the exchange terms. Two equally weighted opposite relaxations with dimensionless biases ±z have partition ratio cosh(z). Changing an effective multiplicity from six to N gives ln(6/N) in free energy divided by RT. This motivates the candidate functions. The one-unit biases and branching order were chosen empirically.

Use [the inherited ion inputs](../overlap36/rubidium36.py). For a pair, let T̄ and H̄ be the means of pure melting temperatures and fusion enthalpies. The inherited harmonic cost is A = (dᵢ−dⱼ)²/(1/kᵢ+1/kⱼ), with contact distance d in bohr and spring k on the same length scale. The bare induced-dipole energy magnitude is p = Eₕ α₋(dᵢ⁻²−dⱼ⁻²)²/2 with molar Hartree Eₕ. Set βᵢ = 12αᵢα₋/dᵢ⁶ and B = 6p/[1−(βᵢ+βⱼ)/2]. Form P = p/(RT̄), D = (B−A)/(RT̄) and S = A/H̄.

| First satisfied condition | Φ | Example |
|---|---|---|
| P₀₁ < P₁₂ | −ln cosh(x₁−x₀) | LiF–NaF–CsF |
| D₀₂ < 0 | ln(6/5) | NaF–KF–CsF and NaF–KF–RbF |
| D₀₁ > D₀₂ | x₂−x₁ | LiF–KF–CsF |
| P₀₂ > 1 | x₂−x₀ | LiCl–KCl–CsCl |
| S₀₂ > 1, both adjacent S < 1, D₀₂ > D₀₁ | ln(6/7) | LiF–NaF–KF |
| Otherwise | 0 | LiCl–NaCl–KCl |

The conditions are independent of composition and instantaneous temperature. Each liquid has smooth chemical potentials in its interior. The correction vanishes for one and two cations. On any face, the active potentials reduce to those of the smaller system. The infinite-dilution potential of a missing species can change. At fixed composition the correction contributes entropy −Rf, with zero added enthalpy and heat capacity. This makes it unsuitable for fixing caloric residuals by itself.

No new simulations or continuous liquid parameter fits were used. The proposal retains eight V12 scalar choices, fixes one shared unit scale and uses one discrete blocking count, at most ten under that convention. The six permutations and one added configuration are fixed structural assumptions. The tree structure and choice among mechanisms add substantial flexibility beyond this scalar count. [Features](results/features.csv) and [term assignments](results/choices.csv) use L, N, K, R and C for Li, Na, K, Rb and Cs.

## How much confidence is justified?

**Selection and transfer.** The formal screen considered 30 local options in the [single-triple calculations](results/basis.csv), then 100 decision rules on each of two parent models. Preliminary trials and the design of the tree used the historical results. Of the 200 combinations, 36 failed a sampled curvature check. For each withheld group, reselect from the 164 remaining combinations by equal-system RMS on the other larger mixtures. Break ties by maximum, pass count and name. Composition grids include the held compositions without their temperatures as labels. This is an internal sensitivity test. A blind test still requires new data.

| Withheld grouping | Scored records | RMS, K | Maximum, K | Below 10 K |
|---|---:|---:|---:|---:|
| One chemistry at a time | 89 | 23.49 | 63.19 | 38 |
| One halide at a time | 89 | 22.08 | 59.38 | 31 |
| One cation at a time, overlapping | 270 | 21.66 | 63.19 | 109 |
| Number of cations | 89 | 23.48 | 77.12 | 31 |

The chemistry-held RMS exceeds the fixed Study 37 value of 22.64 K while the worst error improves. The comparison is asymmetric because the old formula stays fixed. [Holdout results](results/holdouts.csv) and [ties](results/folds.csv) include other selection criteria.

**Sensitivity.** Repeating only the decision tree on 512 inherited joint input perturbations retained the LiF–KF–CsF exchange in 405 and the FLiNaK relaxation in 461. Rb radius and parent energy were held fixed. These are stress frequencies. Averaging the Gibbs corrections by frequency gives 15.14 K RMS, 60.31 K peak, 249 passes and 11 errors above 40 K compared with 10 for the simpler proposal. Its minimum sampled curvature relative to ideal is 0.326. [Route frequencies](results/choice_sensitivity.csv) and [averaged predictions](results/averaged_points.csv).

**Shape and uncertainty.** The proposed model has minimum curvature 0.323 relative to ideal on 9,030 sampled states in the 14 larger systems, from 450 to 1500 K. For the 89 crossings we checked the direction at ±0.01 K and found one sign change per 50 K scan over that range. These checks can miss narrow features. The model agrees with 43 of 45 resolvable slope directions and two of three resolvable bends. Slopes still fail on panels 8a and 10a, and the bend fails on 6a. Some phase changes cause turns. Only **one of 15** reported temperature widths is met, down from two in Study 37. No artificial error bars were added. For [Dixon Fig. 10a](https://www.osti.gov/servlets/purl/3028744), the largest residual is −60.31 K. Sampling the nominal and two extreme horizontal positions against the vertical reading range still gives a best sampled gap of 48.17 K. Plot-reading ranges differ from experimental uncertainties. [Sections](results/sections.csv) and [slope tests](results/differences.csv).

**Phase reactions.** The computed FLiNaK eutectic is 728.61 K, 1.46 K high. The upper crossing at the reported composition is 731.11 K, 3.96 K high. LiF–KF–CsF retains the prior eutectic and peritectic at 653.89 and 675.22 K. For NaF–KF–CsF, one predicted eutectic at 840.79 K falls 2.21 K below one [Table 8](https://doi.org/10.1016/j.molliq.2024.125056) report with a largest concentration difference of 1.50 percentage points. Another report differs by 10.41 K and 11.30 points. [All invariant comparisons](results/invariants.csv) preserve the alternatives.

## A four-cation mechanism fails a separate property test

For FLiNaK with 0, 2.93 and 10 mol% CsF, the primary temperature errors are +3.96, +4.10 and −5.46 K. The latter two correspond to [INL, Table 1](https://inldigitallibrary.inl.gov/content/uploads/50/2026/04/Sort_111146.pdf#page=12) at **10 wt%** and [Dixon, S6](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx) at **10 mol%**. The predicted change is −6.11 K versus an apparent +3.45 K across two protocols. Using the cooling value instead of the heating value gives −0.55 K. A matched experiment is needed to resolve the slope.

At 4.3 mol% CsF and 900 K the model gives 0.725 Pa versus 0.520 Pa from [Sekiguchi, Table 2-5](https://repository.dl.itc.u-tokyo.ac.jp/record/2004895/files/A37006.pdf#page=31), with width 0.018 Pa cited by [Dixon §4.5](https://www.osti.gov/servlets/purl/3028744#page=20). This cross-check assumes the inherited pure-liquid standard and counts monomers plus twice the dimers. The vapor comparison depends on that convention and the thermochemical reference.

We tested an extra local state with Δg/(RT) = −ln[1 + 24c x₀x₁x₂x₃(1−xⱼ)ⁿ] on four-cation systems only. The [190 tests](results/fourth.csv) include controls and 38 discrete choices on each of five bases. Nineteen met the pressure width and had errors below 10 K for INL, Dixon heating and Dixon cooling. All 19 predict a decline and miss the Rb chloride by at least 34.69 K. For example bridge4 with c = 1 and n = 0 gives 0.510 Pa but worsens the chloride from −21.09 to −45.54 K. Reject the universal extra state. The pressure datum was used in this screen and cannot serve as fresh validation.

## Recommended next test

1. Establish the phase assemblage in NaF–KF–RbF and test Na uptake in the Rb-rich solid before changing the liquid. A two-solid trough and a three-solid eutectic have different mass-balance requirements.
2. Resolve the NaF–KF–CsF slope with last-solid measurements around 18–26 mol% NaF on the Fig. 10a path. Keep first arrests distinct. Check the binary LiCl–CsCl reference independently.
3. Freeze this tree before testing matched FLiNaK + CsF temperatures and activities. A future polarization term should predict a temperature-dependent enthalpy or activity signature independently of the phase diagram.

## Reproduce

Extract the package and run from its root with Python 3.13.11. The bundled historical scripts and CSV files are prerequisites for Study 38. They are a subset of earlier studies.

```bash
sha256sum --check --quiet SHA256SUMS
python -m pip install -r overlap36/requirements.txt
bash exchange38/reproduce.sh
```

The run generates 31 CSVs, the [comparison image](compare.png) and the [two-page PDF](study38.pdf). The verification script checks Euler consistency, finite-difference potentials, projected Hessians, Gibbs–Duhem, permutation symmetry of the added terms, reduction on faces and key screen counts. The solid calculation cross-checks exact rational bounds against numerical quadrature. The PDF and last digits of numerical results can vary across software versions.
