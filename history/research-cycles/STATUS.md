# Molten salt research log

The locked criteria are in [PROTOCOL.md](PROTOCOL.md). Dates below use 18 December 2026 UTC.

## 01:19–03:19 · Cycle 1

[Review](cycle1/REVIEW.md) | [Ordering test](cycle1/FINDINGS.md) | [Shared onset](cycle1/FACET.md) | [Reproduction](cycle1/REPRODUCE.md) | [Next plan](cycle2/PLAN.md)

- Every original observation remains. A separate 29-entry numerical stress panel catches a previously underweighted 53.37 K error from the second LiF–NaF–CsF composition in Table S5.
- A nominal three-solid eutectic at either LiF–KF–RbF feed violates the assumed solid balance regardless of liquid. Another conditional result links two LiF–NaF–RbF first-melting temperatures.
- A curvature bound distinguishes a possible failure of a whole liquid family from a failure of fitted solid energies. The angles, state-function inequalities, energy margins and independent verification are in the cycle 1 folder. The possible missing-solid region is a prediction requiring a phase identification.
- Cycle 1 outputs were hashed. A clean temporary extraction passed manifest verification, replay of the source panels and path tests, 6,426 angular checks, 32 vertex checks and 94 interval witness replays. Long subdivision results were validated by coverage and terminal counts in that replay. The original calculation used Python 3.13.11, NumPy 2.5.0, SciPy 1.18.0, Matplotlib 3.11.0, mpmath 1.3.0 and GCC 13.3.0.
- Keep Study 38 as reference. No model passed the all-errors target.

## 03:19–05:19 · Cycle 2

- [Earlier Oak Ridge evidence and binary ordering test](cycle2/ARCHIVE.md) qualifies the cycle 1 source labels. IDs 523 and 524 were reported as minima before being called preliminary eutectics in the later compilation. Their numerical values and the benchmark are unchanged.
- [Review](cycle2/REVIEW.md) · [Binary decomposition and molecular trials](cycle2/MOLECULAR.md) · [Protocol and cluster comparison](cycle2/results/comparison.pdf) · [Ensemble bounds](cycle2/ENSEMBLES.md) · [Reproduction](cycle2/REPRODUCE.md) · [Next plan](cycle3/PLAN.md)
- Study 38 survives all 34 system and five cation exclusions for the molecular comparison. The external assessed NaF–KF substitution yields a 0.70 K gain in maximum error, with two extra wrong slope signs. The worst case remains almost six times the 10 K limit.
- At least 73 ledger and nine numerical points remain beyond reach for the enlarged composition-independent ensemble at nominal feeds with the tested phase assumptions. Direct solid combinations exclude 12 ledger points even with composition-dependent weights. An interval test also rules out a broad additional positive cluster partition at the critical NaF–KF–CsF pair.
- The final clean replay of the main calculations reproduced 91 CSVs and the PDF exactly. A separate 45-case verification with explicit phase amounts was then added and run. No fresh simulations or continuous liquid fits.
- Closure check against stored scores found the same best molecular trial for point RMS, equal-system RMS and maximum (T12_assign). Even the most favorable strict count among the 24 molecular equations was 243, below the reference's 245. Hashes of all 152 cycle 2 files verified after clean extraction. The root input hashes are relative to the project root.

## 05:19–07:19 · Cycle 3

- [Review](cycle3/REVIEW.md) · [Local chloride model](cycle3/LOCAL.md) · [Mechanism tests](cycle3/CONTRAST.md) · [Reproduction](cycle3/REPRODUCE.md).
- The global reference remains Study 38. The strongest new local candidate meets all nine nominal Lu ternary temperature targets under one crystal choice, then misses in the crystal and assay stress tests. Re-selection on withheld sources leaves a 17.80 K peak. The full study retains 146 misses at or above 10 K.
- An independent extraction with third-cycle results removed regenerated 115 CSVs and the four-page PDF byte for byte. Source reviews and fixed design calculations are documented separately from observations.

## Three-cycle outcome

[Research report](REPORT.md) · [Summary PDF](cycle3/results/research.pdf) · [Next plan](NEXT.md) · [Original criteria](PROTOCOL.md). Start with the predicted final melting and remaining solid at 12 mol% NaCl and the outstanding fluoride source audits. No liquid has passed the general goal.
