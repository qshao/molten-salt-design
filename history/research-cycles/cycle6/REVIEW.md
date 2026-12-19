# Cycle 6 | What can the symbolic learner safely choose?

## Discrete search and controls

The [library](results/library.csv) contains 650 expressions, 560 distinct assignments over all twenty ternary faces, 90 with ≤10 counted choices. Some distinct assignments coincide on the sampled systems. Each test is fixed by chemistry before evaluating composition or temperature. The occupancy baseline V12 includes the core from cycle 4 and the archived overlap. Let i,j,k follow increasing contact distance. For each triple add RT times the following dimensionless term using total fractions, with P=6xᵢxⱼxₖ.

| Token | Contribution | Interpretation |
|---|---|---|
| none | 0 | no extra mechanism |
| b4, b5, b7 | P log(6/n) with n=4,5,7 | block two, block one or add one configuration |
| q21, q20 | P(xₖ−xⱼ), P(xₖ−xᵢ) | mean repeat bias |
| m10 | −P log cosh(xⱼ−xᵢ) | opposite shared biases |
| a21 | −P log[1+(e⁻¹−1)xₖ+(e−1)xⱼ] | equilibrated repeat |
| shell | −log(1+30xᵢxⱼxₖ⁴) | one extra configuration for a large-ion-rich six-site motif |
| field | P times the aligned cross energy per permutation divided by RT | cycle 5 saturating response |

The rules net, strong, elastic, spread, gap and skew test the signs of A−B, p−RT̄, A−H̄ or the smaller adjacent pair's distance mismatch, strain or induction minus the larger adjacent pair's equivalent. Here B=6p/(1−mean β), with the [inherited ion inputs](../../mathematical-thermodynamics/overlap36/rubidium36.py). In names such as net_b4_none, the first token after the test applies when positive. Historical branch edits change the previously assigned b5 triples only. The two edit leaves apply to A>H̄ and A≤H̄. This uses the original assignments, including zero on unassigned faces. No editable per-record labels.

The compact search charges eight inherited choices, one per nonzero leaf, one per learned predicate and an additional unit for the field scale. A token fixes direction, degeneracy and functional form together. This convention is favorable to the search. The number of functions tried still creates selection risk. The richer split and historical edits are diagnostics. A single edit counts at least 11, two distinct edit leaves at least 12. Reusing the archive unchanged is a comparison control. No scalar fitting or simulation was performed.

## Selection and stability

Within each training fold rank maximum error, equal-system RMS, new severe errors, fully passing systems, mean square error, then cost. Guarded selection additionally demands a strictly smaller maximum, no higher equal-system RMS, no newly severe point and preservation of every fully passing training system. All rows in a test group are withheld together. Cation folds overlap and are reported individually. Features, thresholds, archive and hypotheses have seen historical data. This is retrospective selection.

| Comparison | Point RMS K | System RMS K | Peak K | Strict passes | >40 K |
|---|---:|---:|---:|---:|---:|
| Study 38 | 15.16 | 17.97 | 60.31 | 245 | 10 |
| V12 | 16.87 | 20.73 | 76.35 | 228 | 14 |
| Compact net_b4_none | 16.67 | 20.53 | 60.56 | 227 | 15 |
| Two leaves net_b4_m10 | 16.21 | 20.20 | 59.38 | 236 | 14 |
| Diagnostic edit_b4_shell | 15.06 | 16.57 | 53.49 | 243 | 11 |
| Diagnostic edit_b5_shell | 15.02 | 16.55 | 60.31 | 245 | 10 |

No assignment in the [screen](results/screen.csv) both lowered the maximum and held system RMS without a new severe error. The isolated shell edit changed only one historical prediction by more than 0.001 K. It improved 524 from +60.12 to +44.14 K. The stronger blocking edit shifted 751 from −60.31 to −40.31 K **and** 15 from +24.85 to +46.49 K. Both are NaF–KF–CsF. Its maximum became the unchanged LiCl–CsCl error. Check [paired records](results/temperatures.csv).

The [compact guarded selector](results/compact/held.csv) retained the archive in every fold, including [cation folds](results/compact/folds.csv). [Forcing a new compact selection](results/compact/forced.csv) gave a withheld system maximum of 81.01 K. With the [larger pool](results/extended/held.csv), the unguarded system, source and broad provenance maxima were 59.38, 60.31 and 76.91 K. Even guarded system selection introduced a new severe error. Omitting Cs gave 79.91 K in the [extended guarded comparison](results/extended/folds.csv). Switching to the collective solid gave [82.38 K](results/solid_scores.csv) at 523 for the reference and both shell edits.

All finalists had positive curvature in the sampled states. The best compact tree reproduced 41/45 resolved slope signs and 2/3 bends. The best peak edit and reference both gave 43/45 and 2/3, with two turns within a phase. The edit passed 31 versus 33 of 70 digitized temperatures. Its 900 K CsF pressure increased from 0.725 to 0.765 Pa compared with 0.520 ± 0.018 Pa using the piecewise reference. See [curves](results/shape_curves.csv), [counts](results/shape_counts.csv), [vapor](results/vapor.csv) and [stability](results/stability.csv). No prospective transfer or global shape guarantee follows.

## Mathematical result

Extend the [cycle 5 separation argument](../cycle5/REVIEW.md) to every binary-preserving polynomial of total degree at most d. Vanishing on each edge requires a factor x₁x₂x₃. Multiply lower terms by powers of x₁+x₂+x₃=1 to homogenize them. This leaves exactly (d−1)(d−2)/2 interior monomials. For each monomial f the perturbation of a fixed trial solid y's drive is f(x)+Df(x)[y−x]. At a stability point z include −D²f(z)[v,v]. A nonnegative combination that annihilates every column and assigns total weight one to solids gives a coefficient-independent lower bound on the maximum precipitation drive.

[First screen](results/degrees.csv) uses 171 interior compositions and six directions. [Refinement](results/refined.csv) uses 741 interior compositions and 24 directions, plus 199 additional fixed K–Rb trial solids. At 904.15 K the Study 38 degree-five witness needs only pure RbF, a solid with 99.5% RbF and five curvature inequalities at four compositions. There is no fitted correction. The [independent check](verify.py) reconstructed rational directions and [positive rational weights](results/rational_weights.csv), cancelled every polynomial column exactly, and recomputed base curvatures from differences of chemical potentials. Base solid drives and curvature values remain numerical. The [verified table](results/verified.csv) includes sensitivity to shifting every offset adversely by 1 J/mol. This sensitivity is numerical and distinct from experimental uncertainty.

| Base | Degree | Lower bound at 904.15 K | At 914.15 K |
|---|---:|---:|---:|
| Study 38 | ≤5 | +532.79 J/mol | +285.13 J/mol |
| Study 38 | ≤6 | −338.79 J/mol | −605.69 J/mol |
| Bare core | ≤5 | +907.06 J/mol | +663.54 J/mol |
| Bare core | ≤6 | +8.52 J/mol | −252.83 J/mol |

Positive excludes a stable final liquid at that temperature under the stated constraints. Negative is inconclusive. The same sign pattern holds with the collective solid. The small +8.52 margin is sensitive to physical inputs. The 914.15 K calculation gives the observation its full +10 K width and another 10 K model allowance. It assumes the same nominal composition and no intervening reentrant freezing. The result concerns additions to a fixed binary and higher-order baseline, with stability also required away from the feed. It does not exclude a different binary input, a genuine liquid split at one of those points, or an onset interpretation.
