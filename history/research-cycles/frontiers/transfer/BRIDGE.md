# Inserting a repeated ion between two unlike neighbors

[Original plan](PLAN.md) · [Expressions](bridge_model.py) · [All results](../results/transfer/bridge/scores_extra.csv) · [Folds](../results/transfer/bridge/held.csv)

This test retains all observations and solid choices. With pair excess costs relative to like contacts, replace b–c and r–r by b–r and c–r. The gain depends on the repeated species. Treat the exchange at the random mixed triplet probability P either as a fixed entropy bias or as a true energy divided by RT. For the latter, log-partition averaging gives an enthalpy contribution P times the posterior mean energy and a heat capacity P Var(E)/(RT²). These satisfy the standard thermodynamic derivative relations. The two-orientation version gives half weight to each of ±E. In the mean-only law there is no redistribution and the exchange heat capacity is zero. Neutral spectators outside each triple have zero bias. Sums over triples use global fractions. Retaining the binary limits does not make the surfaces invariant to artificially duplicating an ion. The assumed response of distinguishable species remains a hypothesis. The screened polarization uses inherited descriptors. No measurement supplies the exchange itself.

| Model | RMS K | Equal-system K | Worst K | <10 K | >40 K | Fully passing |
|---|---:|---:|---:|---:|---:|---:|
| Study 38 | 15.16 | 17.97 | 60.31 | 245 | 10 | 8 |
| Project SP | 18.26 | 29.22 | 97.94 | 256 | 20 | 6 |
| V12 | 16.87 | 20.73 | 76.35 | 228 | 14 | 6 |
| Negative middle contrast enables q21 | 15.84 | 20.23 | 62.70 | 234 | 11 | 5 |
| Centered entropy, equilibrated | 17.87 | 22.14 | 67.40 | 227 | 20 | 5 |
| Negative middle contrast enables shell | 22.65 | 21.77 | 112.97 | 223 | 26 | 5 |

The favorable q21 branch adds RT P(x_largest−x_middle) only if the middle ion lowers the surrogate exchange cost. It has one severe new failure and loses three fully passing systems. Only one of the 15 records with a width is inside its reported interval, matching the count for Study 38. Its 900 K CsF pressure is closer at 0.630 versus 0.725 Pa, still outside 0.520±0.018 Pa on the piecewise pressure convention. It loses two resolved slope signs, adds three within-phase turns and drops from 33 to 25 strict passes on the 70 plot observations. [Shape](../results/transfer/bridge/shape_counts.csv) and [pressure](../results/transfer/bridge/vapor.csv). Dropping the polarization feedback only in the new fields reverses the middle sign in LiCl–RbCl–CsCl and leaves the best peak unchanged. [Sensitivity](../results/transfer/bridge/sensitivity/scores.csv)

All tested controls and trials miss the hot side at 524 and the cold side at 751. The most favorable individual endpoint drives are +835 and −98 J/mol respectively. The widest predicted 751−15 difference is 19.00 K against 96.47 K observed. The smallest possible worst error of any member on these two points is therefore at least 38.73 K by the triangle inequality. [Necessary constraints](../results/transfer/bridge/demands.csv)

The analytic derivatives pass numerical spot checks and 240 explicit partition identities. Four energy variants show a negative direction at 450 K, in a region likely below freezing. The worst case occurs on the fluoride Na/K/Cs surface. All multicomponent numerical roots in this test had sampled relative curvature over 0.329 and decreasing maximum drive. This is local evidence only. [Broad sample](../results/transfer/bridge/stability.csv) and [roots](../results/transfer/bridge/at_root.csv)

The compact group includes the core, V12 and all nominal candidates costing at most ten choices. Offset energy variants cost eleven and are excluded. The discrete controls count each preset law as a leaf, consistent with cycle 6. No guarded switch. Forced selections give worst held errors 81.01 K by system, 85.86 K by source, 112.97 K by provenance and 76.35 K by halide. No candidate warrants promotion.
