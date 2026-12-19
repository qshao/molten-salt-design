# Molecular model comparison and consequences

Frozen criteria are in [the protocol](../PROTOCOL.md). Study 38 is the archived reference. SP denotes the project implementation of Sangster–Pelton for the liquid with common solids and standards. The external binary interventions are explanatory controls. They use assessed functions with many historical coefficients and data overlaps. None is eligible for promotion as a new compact law.

## 1. Where do the useful changes come from?

Write the excess Gibbs energy as a pair extrapolation plus a residual. On each binary define bᵢⱼ(u) = gᴱᵢⱼ(u)/[u(1−u)]. The apparent endpoint division cancels algebraically. In any higher mixture use the symmetric Muggianu extension Σ xᵢxⱼ bᵢⱼ((1+xᵢ−xⱼ)/2). The exact decomposition in [surfaces.py](surfaces.py) converts the original optimized harmonic radial energy into its binary part plus the change caused by sharing the coordinate. The blocking remainder is −½ Σ xᵢ xⱼ (1−xᵢ−xⱼ)(Cᵢⱼ+Cⱼᵢ). Overlap and the selected repeat term vanish on binaries. The last two are linear in T for the original model and contribute no excess enthalpy or Cp. The shared radial and blocking terms contribute enthalpy but no Cp. The empirical SP liquid uses a temperature-independent pair enthalpy and entropy.

The full scalar Gibbs function is differentiated after every replacement. Against archived Study 38 and SP, [closure](results/closure.csv) is within 3e−11 for all stored comparison quantities over 391 points. [780 checks](results/derivatives.csv) cover extensive partials, Gibbs–Duhem, projected Hessian, enthalpy and Cp. The code also checks limits of active components when missing species tend to zero. Original data and phase energies remain fixed.

| Liquid intervention | Point RMS K | System RMS K | Worst K | Pass /391 | All pass /34 | Above 40 K | Inside /15 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Study 38 |15.16|17.97|60.31|245|8|10|1|
| SP |18.26|29.22|97.94|256|6|20|1|
| Study 38 pairs alone |18.75|29.80|113.50|221|6|16|1|
| SP pairs + original residual |15.57|18.29|64.72|262|7|12|2|
| Replace LiCl–CsCl |14.45|17.53|60.31|258|8|9|1|
| Replace LiF–RbF |14.61|17.52|60.31|247|8|6|1|
| Replace NaF–KF |15.01|17.87|59.62|246|8|10|2|
| Remove overlap |16.94|26.85|99.09|232|7|13|1|
| Remove selected repeat term |16.87|20.73|76.35|228|6|14|1|

See [full paired scores](results/scores.csv), [individual temperatures](results/temperatures.csv), [binary and descendant effects](results/pair_effects.csv) and [all numerical comparisons](results/numerical_scores.csv). Each RMS uses the same individual errors. For system RMS each chemistry receives equal weight on its mean squared error. The strict pass fraction and the count above 40 K are separate. Reported widths are compared only where supplied.

- LiCl–CsCl gains 19.25 → 7.77 K RMS on 26 binary entries and 17.24 → 13.75 K on two descendants. The latter is very weak transfer evidence. LiF–RbF improves 28.03 → 8.33 K on ten binary entries yet worsens 28.94 → 30.90 K on six descendants. Its [calculation depends on which historical diagram is used](ARCHIVE.md). Its [two-feed exclusion](results/pair_bounds.csv) worsens.
- NaF–KF moves 8.79 → 5.47 K on eight binary entries and 25.09 → 23.90 K on 24 descendants. It moves the maximum from 751 to 524. In the [70-marker shape check](results/shape_counts.csv) the number of correctly signed resolved slopes falls from 43/45 to 41/45. Within-branch turns increase from two to four. Both recover 2/3 resolved bends. The LiF–NaF substitution alone retains 43/45 slopes and reaches 3/3 bends, but the worst error is unchanged. Turns warrant investigation, especially if inside one branch. A single branch switch is not grounds for rejection.
- SP pairs with the Study 38 residual lift the pass count to 262 yet create nine new severe misses. Removing the selected repeat term loses the observed LiF–KF–CsF eutectic then peritectic sequence. [Reaction tests](results/sequence.csv) show why locating stationary solutions is insufficient. SP and the Study 38 pairs alone find ten roots each, but give two eutectic classifications in this test.
- A single LiF–CsF exchange puts the calculated Cs pressure inside the published interval. It degrades binary RMS from about 14.35 to 32.91 K, with eight new severe misses globally. The [new two-channel vapor test](VAPOR.md) also finds the K pressure too low. The pressure gain cannot justify the exchange.

## 2. Molecular distinguishability

The [predeclared hypothesis](HYPOTHESIS.md) examines an identity problem. Split KF in an artificial 21/79 NaF/KF mixture into equal amounts of two labels whose complete physical descriptors approach equality. Keep the ideal mixing bookkeeping separate. In the inherited limit, six unsuppressed local arrangements are counted simply because the labels differ. At 904.15 K this changes the overlap by −2329.94 J/mol. The [range for implemented repeat choices](results/clone_limit.csv) still leaves a spurious shift from −2557.76 to −2056.54 J/mol. The original material list forbids duplicate keys. This is a test of a proposed physical extension to coincident descriptors, not a measured shift or a numerical error in the archive.

For two Gaussian radial distributions with means dᵢ and variances vᵢ = RT/kᵢ define their overlap by the integral of the square root of the density product, the [Bhattacharyya coefficient](https://www.jmlr.org/papers/volume5/jebara04a/jebara04a.pdf#page=4). Independent contacts give a kernel

    Kᵢⱼ = [(4vᵢvⱼ/(vᵢ+vⱼ)²)^(1/4) exp(−(dᵢ−dⱼ)²/[4(vᵢ+vⱼ)])]^z.

This is a Gram matrix. The additional assumption is that a triple weight scales with the determinant of its three-index submatrix. It vanishes continuously when two local distributions coincide. Allocate occupancy as xᵢ[1−exp(−12 uᵢ)]/uᵢ with uᵢ = Σ Kᵢₘ xₘ. A series supplies the analytic limit. Project a third label in the blocking term onto the two possible repeat species. Use four repeat-state alternatives (omitted, similarity difference, pair assignment and three-way assignment), z = 1, 6 or 12 and either current T or fixed ion-specific melting temperatures for the variances. The comparison is 24 explicit choices plus two controls. Seven inherited choices remain if state multiplicity is tied to six. Counting the frozen repeat scale, repeat loss and shell exponent as well gives at most ten scalar entries. Temperature rule and repeat selector define discrete equation variants in the disclosed search. Counting those model choices as further adjustable parameters would disqualify these variants even before comparison. This count does not measure historical search cost or database complexity. No inference of microscopic quantum effects follows from this classical test.

[Implementation](environments.py) uses analytic composition derivatives. A Cauchy contour for temperature derivatives is checked against a smaller radius, a different order and finite differences. [52 checks per variant](results/local_checks.csv) cover both halides and two through five cations, including cloned labels, permutations and face deletion. The explicit clone harness omits triples containing repeated keys. It cannot alone establish continuous descriptor limits for distinct keys. The determinant handles those vanishing terms for the new class. The no-determinant control retains this issue even when an explicit duplicate is merged. Discrete selector boundaries in descriptor space have no general continuity guarantee. Curvature minima below are sampled, with no global certificate claimed for the new candidates.

| Model | RMS K | System RMS K | Worst K | Strict passes | Above 40 K | Numerical 29 RMS / worst K | Inside /11 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Study 38 |15.16|17.97|60.31|245|10|19.37 / 53.37|2|
| T12_assign |16.13|22.66|85.47|237|10|19.29 / 51.54|2|
| T12_diff |16.15|22.83|89.39|239|10|19.03 / 50.20|3|
| T6_diff |16.53|24.63|101.47|243|11|18.32 / 45.54|1|

[Full results](results/local_scores.csv), [numerical rows by protocol and source](results/local_numerical.csv), [endpoint constraints](results/local_constraints.csv), [shapes](results/local_shape_counts.csv) and [reaction sequence](results/local_sequence.csv). The nominal T12_assign minimum curvature is 0.450 times ideal at the tested ledger states. It keeps the resolved sign counts and LiF–KF–CsF sequence but loses six of the original 33 strict passes in aggregate on the 70 markers. Some subset RMS values improve. No new candidate meets the promotion rules.

## 3. Why the molecular change failed

For T12_assign toggle the blocking assignment, finite occupancy allocation, determinant and repeated-state assignment independently. These 16 artificial controls are for attribution only. Average the marginal change over all 24 orders of inclusion. The contributions add exactly even across a change of the active solid.

| ID | Total change K | Blocking | Occupancy | Determinant | Repeat assignment |
|---|---:|---:|---:|---:|---:|
|517|+18.95|0.00|+11.70|+7.25|0.00|
|523|+44.52|+10.45|+23.89|+10.18|0.00|
|524|+24.18|0.00|+19.40|+4.79|0.00|
|751|+0.79|0.00|+0.90|−0.11|0.00|

[Attributions](results/factor_attribution.csv) and [all intermediate scores](results/factor_scores.csv). For the Rb cases the loss is dominated by sharing occupancy between similar local environments. The [KF insertion analysis](INSERTION.md) shows the more demanding requirement. Even the original law assigns the wrong direction to the Na/Rb contrast for a proposed congruent minimum. The new term weakens KF stabilization without supplying the missing derivative. At ID 524 and 904.15 K the excess enthalpy changes by about −153 J/mol and excess Cp by just +0.002 J/mol/K. Excess Gibbs changes by +694 J/mol. Entropy dominates the change at that feed.

## 4. Caloric checks and withholding

[Auxiliary tests](results/aux_thermal_scores.csv) use the [original sources and cautions](../../mathematical-thermodynamics/overlap36/sources.md). For the 25 LiF–KF enthalpy entries Study 38 gives RMS 416 J/mol, peak 1336 and 22 inside the supplied scales. SP gives 475, 1505 and 15. For the three LiCl–KCl entries they give 138/225 and 555/768 J/mol. Weighted enthalpy slopes for nine mixed fluoride samples yield RMS 6.66 vs 14.74 J/mol/K and six vs three inside their scales. NaCl activity comparisons in KCl use two distinct EMF series with disputed junction effects. Both models have RMS near 2.4–2.6 kJ/mol. These inherited tests overlap earlier development. All new molecular candidates preserve binary properties exactly. [Comparisons to assessed enthalpy curves](results/aux_assessed_scores.csv) are model differences only.

The [grouped replays](results/grouped.csv) withhold each system, halide, cation count, source hint or broad provenance group. For each fold screen models on the complement, then rank by worst error, equal-system RMS, new severe errors, fully passing count and point RMS. The firm screen allows no new severe cases, no loss of full systems, no increase in system RMS and requires lower worst error. Fallback is Study 38. The forced-choice control removes that screen. [Every selection](results/folds.csv), [row prediction](results/cross.csv), [qualified panel](results/qualified.csv) and [width or severe error](results/severe_widths.csv) is archived.

All 34 chemistry folds revert to Study 38 for the new molecular class. Forcing a molecular choice gives pooled RMS 16.26 K, equal-system RMS 23.19 K and peak 94.27 K. With ten broad source groups the forced result is 16.28/23.30/95.59 K. All 34 system folds select the external NaF–KF exchange in its own comparison pool. Holding out broad provenance groups yields 15.05/17.92/59.62 K with that external pool and fallback. The result is retrospective. Source identifiers are partly inferred, parameters and structural rules have seen legacy data, and SP contains historical information beyond these folds. Three quaternary rows cannot establish transfer or an advantage at greater complexity.

[Five additional tests](results/cation.csv) remove all systems containing a chosen cation from each selection step. Every molecular selection keeps Study 38. The external pool selects the NaF–KF exchange with Li, Rb or Cs withheld, and LiCl–CsCl with Na or K withheld. The Li holdout worsens from 17.12 to 17.21 K equal-system RMS. Each ion participates in multiple mixtures, so these test sets overlap. Do not pool their scores.

[Matched protocols](results/protocol_pairs.csv) cover nine heat/cool pairs at the same stated feed from one source table each. Their separations run from 0.3 to 4.7 K. Both readings fall within 10 K of Study 38 for seven pairs. Neither of the two exceptions can be rescued by choosing which reading to keep. The model underpredicts the S5 LiF–NaF–CsF liquidus by 50.07 and 53.37 K and the NaCl–RbCl pair 668/669 by 23.20 and 19.00 K. No pair of the three with stated widths has both readings covered. This checks protocol sensitivity. Shared composition, calibration or event-label errors can affect both readings together. See [all numerical predictions](results/numerical_rows.csv).
