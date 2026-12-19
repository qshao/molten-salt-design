# Study 32 | A separate mechanism for each ternary system

**Decision.** Keep the trace reference. The search cut the worst held-out error under the supplemental S5 composition convention. Its RMS rose, and the worst-error advantage disappeared under the printed composition convention. The quaternary model still predicts too much liquid at the INL onset. The strongest case for further work is to expand the physics available to each node and validate on entire experiments.

## Test and comparison

We used the 70 upper liquidus markers from [Study 31](../melting_events/README.md) assigned to the eight panels in [Study 29](../statistical_network/results/panels.csv). Curves come from the same study and some share phase boundaries. The exercise is retrospective. Checks on one experiment cannot demonstrate transfer to a new lab. We reused the panel identities and verified every composition and temperature against the earlier records.

| Mechanism selection | S5 RMS / max (K) | Printed RMS / max (K) |
|---|---:|---:|
| Frozen trace reference | 20.46 / 62.85 | 37.16 / 136.57 |
| One choice across systems, held-out curves | 22.33 / 62.85 | 38.47 / 137.79 |
| Separate choices by ternary, held-out curves | 21.46 / 56.57 | 38.20 / 138.82 |
| Separate choices using all curves for selection and scoring | 19.94 / 56.57 | 36.85 / 136.53 |
| Best available prediction at each point after seeing the answers | 18.11 / 56.57 | 35.74 / 136.53 |

The last row is a lower bound for choosing individual predictions from the restricted library. It represents neither a consistent Gibbs function nor a bound on new algebraic combinations. Under S5 the selected mechanisms already attain that maximum-error floor. This floor is set by one NaF–KF–CsF marker. The single-curve gains are small relative to the uncertainties in composition assignment and digitization.

## Symbolic grammar

This pilot uses exhaustive discrete structure selection. It trains no neural network and fits no continuous coefficient. We retained 45 labeled alternatives, including the reference, from [the earlier screen](../melting_events/results/screen.csv). Each had passed both pressure and upper-temperature checks in its original form. The repulsive wall family was excluded because all three wall models investigated closely in Study 31 showed negative liquid curvature somewhere on the mesh. Some remaining labels coincide on particular ternaries. Only the assembled models underwent full grid checks here.

An admissible expression selects zero or one of the prior projected shell terms per Cs-bearing ternary. The physical ingredients are shared deformation, cloud size, a neutral charge-transfer proxy and a combined shell with vibrations. Each may carry a fixed encounter probability. This pilot limits the number of nodes and preserves the ten inherited adjustable liquid coefficients. Discrete choices still consume statistical information. The same underlying experimental program influenced the prior library.

For each held-out panel, the global rule uses all other panels. The system-specific rule uses the other panels of that ternary. For each option, divide its training RMS and maximum error by the trace values on exactly those rows. Minimize the larger ratio, then the mean ratio, then use the order in the inherited screen with trace first. Pool the held-out point residuals after all eight selections. A fold is a curve, never a random set of neighboring points. Only two independent panel labels are available for each Li-bearing ternary. The supplemental and printed interpretations differ only for LiF–NaF–CsF.

## One Gibbs energy with system-specific terms

The all-data S5 selection is the trace on LiF–NaF–CsF, the charge term activated by at least three Cs contacts on LiF–KF–CsF, and the combined term with coordination-weighted three-contact probability on NaF–KF–CsF. The alternate printed selection changes the first choice. These are hypotheses about the mechanism, with no direct identification of the electronic structure.

For each ternary A let $s_A=\sum_{i\in A} x_i$ and $y_i=x_i/s_A$ within A. Each selected residual $Q_A$ vanishes on binary edges. We tested

$$g^E=g^E_{\rm trace}+\sum_A s_A^3 Q_A(y_A,T).$$

The weight is the probability that three independent draws all belong to A. Overlapping terms add and these weights are not a partition of unity. This is a proposed ternary continuation. The cubic power ensures the limit of a triplet monomial is its original product in the full composition. On an active face it recovers the selected law exactly. There are no hard switches between models as composition changes in the interior. A term contributes $s_A^2(\bar Q_{A,i}+2Q_A)$ to the ordinary derivative for members of A, zero for other members. The partial molar shift then uses the standard molar Gibbs projection. Only derivatives along the active face are used on boundaries.

The S5 assembly predicts 0.52235 Pa at the pressure point, 729.04 K at 10 mol% CsF, and positive curvature and heat capacity at all 736 checked states. These are checks on the full-data assembly. At 10 wt% CsF it predicts first liquid at 624.40 K and 22.72% liquid by mass at 651.75 K. It predicts 9.01 wt% elemental Cs at 725.15 K, compared with 12.03 wt% sampled on cooling. The sampling and equilibrium assumptions in [Study 31](../melting_events/README.md) remain critical. The phase-only inequality from that study also fails directly for this new model, even with the lower 651.75 K onset and 671.2 K upper ternary temperature. The 91-case exclusion did not automatically extend to these new functions.

## Reproduce

Use the current workspace or extract the [study package](../symbolic_faces_study.zip) with sibling directories intact. In the extracted root verify **sha256sum --check --quiet SHA256SUMS**. Use Python 3.13 with the packages in requirements.txt and run **bash symbolic_faces/reproduce.sh** from there. The numerical search reuses the archived predictions. Prior scripts are supplied for regenerating them independently. The assembly checks Euler consistency, composition and temperature derivatives, recovery on ternary faces, phase balance and local curvature. The phase callback is temporarily redirected to the new residual while computing the branch curvature. No original study files are edited.

See [selection](results/selected.csv), [held-out predictions by curve](results/folds.csv), [comparison](results/comparison.csv), [by system](results/systems.csv), [assembled models](results/network.csv), [grid](results/curves.csv) and [phase inequalities](results/margins.csv). A finite stability grid cannot certify global convexity.
