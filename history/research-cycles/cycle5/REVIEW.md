# Cycle 5 | A conditional exclusion and a failed electronic correction

## What the mathematics establishes

At record 524 use x=(.21,.05,.74) in NaF/KF/RbF order and T=904.15 K, 10 K above the reported center. If this represents final melting with a stable liquid above the crossing, each candidate solid must have nonpositive precipitation drive. For a fixed trial solid y the drive changes by y·δμ. Include both pure RbF and the K–Rb solid optimized under the *unchanged* model. Their compositions remain allowed after a liquid change even if they cease to be optimal. For the cycle 4 small-ion law added to Study 38, one solid requires a coefficient of at least +274.46 kJ/mol and pure NaF permits at most +127.68. See [fixed direction constraints](results/hot.csv). This eliminates either sign even before checking stability.

More generally, every polynomial of degree ≤4 vanishing on the three binary edges can be written as x₁x₂x₃(c₁x₁+c₂x₂+c₃x₃) on this simplex. At one temperature the three c can take arbitrary values. For each trial use offset d and row a giving d+a·c. For stability include the negative directional liquid curvature −wᵀG″w ≤0 at a second composition. The vector w has unit length in the ideal mixing metric. Choose nonnegative weights such that the solid weights sum to one and the weighted coefficient rows sum to zero. Then

    max solid drive ≥ weighted solid drives + weighted negative curvatures
                    = sum of weighted offsets.

The [four rows for the reference](results/witnesses.csv) use the two Rb-rich solids and the Na↔K and Na↔Rb directions at (.6,.2,.2). Their lower bound is **903.02 J/mol**. The alternative collective crystal gives 898.63. Starting with the bare core gives 1280.92 and 1269.96 using two stability points. All four witnesses cancel coefficients to numerical precision. This is a finite numerical separating certificate with large margins for the specified phase and liquid inputs. It excludes the entire quartic family of *additive corrections* under the stated stability assumption even for temperature-dependent coefficients. This is distinct from the older [solid reaction exclusion](../../mathematical-thermodynamics/exchange38/solid_bound.md).

Important limits apply. The [solid-only search](results/dual.csv) gave no such certificate for independent fourth-site coefficients. Requiring support at the feed against 171 trial liquids at 5 mol% spacing also failed to exclude a general quartic [or higher degrees](results/support.csv). These are inconclusive tests. A real miscibility gap elsewhere, a different binary model, different phase attribution or a different feed could alter the conclusion. A positive drive is an energy bound, with no direct conversion to a temperature error. The same curvature test did not exclude 517, 523 or 751. Never drop these data.

## Molecular results

All perturbations replace the two archived environment terms on the five-choice core. The [equations](PLAN.md) use inherited model inputs. The ion polarizabilities are effective inputs, consistent with the convention in [Table 1 of the polarizable-ion study](https://www.jstage.jst.go.jp/article/electrochemistry/92/4/92_23-69160/_html/-char/en). No quantum simulation or charge measurement was performed. The quartic saturation scale is a nondimensional hypothesis. The cross energies vanish if one adjacent field contrast vanishes. The neutral mode predicts bare displacements 0.087–0.414 electron units across 20 triples, highly sensitive to its assumed hardness. Its 239.27 K peak strongly disfavors this unscreened proxy. The response models add at most five choices for mechanism, scale convention, saturation, orientation and multiplicity. In the shell models the five are shell length, repeated identity, multiplicity rule, energy proxy and partition rule.

For one local shell take P equal to the multinomial motif probability and Z=1+P[exp(−E/RT)−1]. The correction −RT log Z has enthalpy E p and heat capacity E²p(1−p)/(RT²), p=P exp(−E/RT)/Z. Separate triple partitions assume independent neighborhoods. The product trial suggests how to reverse a partial potential. The full log derivative must be checked. A large-ion shell with the Lu energy reduced the core hot drive at 524 from 1843 to 1490 J/mol, still worse than Study 38 at 1209. Three field-driven shell forms all had negative sampled curvature. threeP and largeP failed the 400–1550 K bracket at 15 and 1 higher-order rows respectively. Some showed repeated sign changes. They were rejected before whole-ledger scoring without removing a single event from the denominator. tinyP was scored as an unstable diagnostic. The opposed nonlinear response also showed negative curvature.

| Model | Point RMS K | Equal-system RMS K | Worst K | New severe | Resolved slopes /45 |
|---|---:|---:|---:|---:|---:|
| Linear cross | 21.57 | 27.09 | 94.98 | 19 | 35 |
| Saturated aligned | 19.28 | 26.64 | 95.29 | 13 | 37 |
| Two orientations | 18.59 | 30.02 | 109.53 | 7 | 41 |
| Two-state competition | 17.67 | 26.85 | 100.23 | 4 | 41 |
| Large-ion Lu shell | 22.33 | 30.06 | 101.46 | 23 | 35 |

[Scores and widths](results/scores.csv) · [crossings at 25 K spacing](results/crossings.csv) · [stability](results/stability.csv) · [shapes](results/shape_counts.csv) · [transfer](results/held.csv). No new model was selected on any system fold. The observed deterioration does not establish the absence of electronic effects.
