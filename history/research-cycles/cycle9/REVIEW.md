# Cycle 9 | The gain depends on the withheld record

[Design](PLAN.md) · [All expressions](results/library.csv) · [Screen](results/screen.csv) · [Finalist diagnostics](results/scores.csv) · [Withholding](results/diagnostic/held.csv)

## Model and search

Use the V12 occupancy surface and a dimensionless correction multiplied by RT. For each triple i,j,k in order of increasing ionic size write p=xᵢxⱼxₖ using total fractions. The two new blocking laws are

    log(u) branch      −ln[1−p(1+u)]
    avg(u) branch       6p(1+u) ln(6/5)

where the labels log0, log1 and log2 use u=xᵢ,xⱼ,xₖ respectively and 3,4,5 use their complements. The first expression removes the probability of one ordered triple and a fraction of another. The second assigns the same conditional count times a fixed per-configuration cost. It is a linear mean penalty. Both are entropy hypotheses. The alternative low-strain leaf uses the entropy projection of [cycle 8](../cycle8/REVIEW.md). When other cations are present, pool all outside edges into a neutral reservoir for each triple. Each active triple has its own partition in this search. This is an approximation to joint sharing across all triples. Face limits are consistent.

The rule tests strain A against screened induction B and mean fusion enthalpy H. Net-positive cases A>B use the high leaf for A>H and the low leaf otherwise. Other triples retain either the original Study 38 repeat or zero. On the sampled faces the high and low branches primarily separate NaF–KF–CsF from NaF–KF–RbF. LC denotes the LiCl–CsCl replacement and NK the NaF–KF replacement. Both use cycle 7 SL. Binary interventions replace the symmetric pair term everywhere including higher systems. No chemical potentials or temperatures are averaged across models.

The [main enumeration](search.py) gives 1,005 expressions and 1,000 unique assignments before accounting for unobserved mixtures. Only seven qualify at ten choices or fewer. The V12 baseline costs eight, a fitted predicate and leaf one each. The diagnostic archive branch starts at ten, with two predicates, up to two active leaves, two conditional blocking decisions, three extra decisions for a specified shell treatment, and four coefficients per modified binary. This is conservative bookkeeping of modeling choices. Some assignments behave alike on all measured rows. Because V12 leaves little room, a separate [compact core search](compact.py) enumerates 208 expressions with 176 unique assignments using nine or ten choices. Its best peak is 101.25 K. The compact V12 winner reaches 60.56 K. Both lose to the reference.

## Necessary constraints before interpretation

On the main library, the minimum of the cycle 6 degree-five weighted sum is +362.10 J/mol. Even for nonpolynomial candidates this same nonnegative combination must be nonpositive if all constituent constraints are satisfied. Every model also fails the direct drive test at 524, with minimum +789.44 J/mol at 904.15 K. The largest predicted gap at 751 versus 15 is 12.603 K. If both are final melting at the nominal compositions, the measured gap of 96.472 K implies at least **41.93 K** maximum absolute error for every main-library assignment by the triangle inequality. The gap is a stronger diagnostic than the value of an isolated peak. It is conditional on these observations. No envelopes were used to relabel or discard data. Full scoring was retained to show partial gains.

## What helped

The training selector ranks peak, average of the four largest distinct system maxima, equal-system RMS, point RMS, then count and name after requiring a lower peak, no higher system RMS, no new severe errors and no lost fully passing training systems. Study 38 is the fallback. Raw and forced results are separate. The guard uses training errors only. Shape and derivative checks on finalists are independent rejection criteria after scoring. Candidate design and empirical inputs used historical evidence. Withholding is retrospective.

| Comparison | Point RMS K | System RMS K | Mean worst four K | Maximum K | <10 K | >40 K | Correct slopes |
|---|---:|---:|---:|---:|---:|---:|---:|
| Study 38 | 15.16 | 17.97 | 56.02 | 60.31 | 245 | 10 | 43/45 |
| Compact V12, pos_b4 | 16.67 | 20.53 | 57.23 | 60.56 | 227 | 15 | 41/45 |
| Both binary interventions, log2, half | 14.49 | 16.03 | 48.87 | 50.15 | 249 | 9 | 41/45 |
| LC intervention, log4, half | 14.55 | 16.10 | 48.99 | 50.15 | 246 | 9 | 43/45 |

Both large diagnostic models retain eight complete passing systems but require 27 and 23 choices respectively. See [tail scores](results/tail.csv). In the first, 8 changes from +53.49 to +32.37 K, 524 from +60.12 to +42.20 K and 751 from −60.31 to −46.71 K. Record 15 moves from +24.85 to +39.51 K and 752 from +4.45 to +22.33 K. The worst three chemistries become LiF–NaF–RbF at 50.15 K, LiF–KF–CsF at 50.01 K and LiF–RbF at 48.63 K. These three do not use the changed terms. The [29-row comparison](results/numerical.csv) remains at 16 strict passes and a 53.37 K maximum. Width coverage increases from 2 to 3 out of 11. The CsF pressure still misses the measured range at 0.718 Pa on the piecewise reference.

## What failed

[Shape comparison](results/shape_counts.csv) identifies two extra within-phase minima in NaF-led panels 10c and 10d with both binary interventions. Holding log2 and half fixed while removing the NK intervention restores 43 slopes and two within-phase turns [in the ablation](results/ablate/shape_counts.csv), but the peak rises to 57.22 K. Reselecting the high-strain term as log4 recovers 50.15 K with the original sign counts. The latter still passes only 31/70 digitized temperatures versus 33 for the reference. The shape test uses eight sampled sections, not a global proof. [Focused curvature sampling](results/focused.csv) on NaF–KF–RbF and NaF–KF–CsF gave positive minima for the finalists. The collective K–Rb crystal takes the peak back to 82.38 K for both diagnostics and the reference [at 523](results/collective.csv).

| Guarded selection on remaining rows | Point RMS K | System RMS K | Peak K |
|---|---:|---:|---:|
| Withhold systems | 14.61 | 17.63 | 60.36 |
| Withhold sources | 14.82 | 17.76 | 66.06 |
| Withhold broad source families | 14.67 | 17.69 | 66.06 |
| Withhold halides | 15.42 | 18.17 | 76.35 |

The lone measured NaF–KF–RbF row supplies almost all evidence for the low-strain leaf. Without this system, training chooses no extra low-strain term, returning +60.36 K. All five [cation omissions](results/diagnostic/folds.csv) worsen the corresponding maximum. The [restricted pool without NK](results/without_NK/held.csv) also fails with 60.91 K withheld system peak and one new severe case. Neither [compact V12](results/compact/held.csv) nor [compact core](results/core/held.csv) displaces Study 38 in guarded system selection. No model is promoted.
