# Reproducing cycle 2

Run this in the extracted package or in the original workspace. The scripts use the sibling cycle1, research-plan and mathematical-thermodynamics directories with their saved inputs. The checksums are relative to the directory indicated below.

~~~sh
# At the root of the extracted package
sha256sum -c MANIFEST.sha256 --quiet
cd research-cycles
sha256sum -c cycle1.sha256 --quiet
sha256sum -c cycle2.sha256 --quiet
cd cycle2
python check41.py
bash replay.sh > /tmp/cycle2.log
~~~

Python 3, NumPy, SciPy, Matplotlib, mpmath, a C++17 compiler and standard binary64 math with no fast-math flags are required. The original versions are in [STATUS](../STATUS.md). Use bash and Linux multiprocessing. The replay sets single-threaded BLAS. Some scripts run parallel workers. Use the supplied relative locations and do not disable Python assertions. Runtime on the development host is a few minutes. The short check aggregates the saved predictions again. The full replay also recomputes the functions, endpoint checks, angular tests, source replays, derivative checks, interval witnesses and graphics. Minor last-digit changes across platforms or solvers are possible. Check numerical reserves alongside hashes.

- [Model decomposition](MOLECULAR.md) explains the paired and molecular trials. Both [the original plan](PLAN.md) and [the additional hypothesis](HYPOTHESIS.md) predate the corresponding trials. [Ensembles](ENSEMBLES.md) and [partition bounds](SHELLS.md) are post-trial analyses.
- [Historical sources](ARCHIVE.md), [two-solid minima](TROUGHS.md), [thermal strip](THERMAL.md) and [insertion](INSERTION.md) document the identities of the special observations. Source locations and uncertainties are part of the evidence.
- [Vapor analysis](VAPOR.md) describes the spreadsheet selection, conversions, gas properties, rights and limitations. For the optional primary data replay, obtain the linked v2 archive and run python primary_vapor.py /path/to/archive.zip with openpyxl installed. This verifies the archival digest and regenerates three reduced inputs. It is unnecessary for the standard reproduction. The public reports, article figures and full auxiliary archive are referenced at their original locations. No fresh thermochemical or simulation data are generated.
- [Comparison figure](results/comparison.pdf) and [review](REVIEW.md) summarize the decisions. Preserve all failed model outputs.
