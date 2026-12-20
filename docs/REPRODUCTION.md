# Reproduction record for the molten alkali halide manuscript

Local verification on 20 December 2026 used Ubuntu 24.04.4 on ARM64, CPython 3.13.11, GNU Make, TeX Live 2023 and Poppler 24.02.0. The [Python lock file](../requirements-lock.txt) includes the direct requirements and their dependencies. Installation was tested in new virtual environments from downloaded wheels with the package index disabled. The complete calculation used one OpenBLAS and OpenMP thread per process. Python assertions were enabled.

## What was repeated

| Calculation | Starting point | Check |
|---|---|---|
| Installation | Clean source copy and empty Python environment | Built and installed the package and ran pip check |
| Research archive | 3,095 files in history | Source, cycle and full archive checksums passed |
| Current package | Installed package and independent calculation from copied sources | 56 tests, verification of six sufficient designs and exclusion of smaller designs, seven new predictions, two historical reference scores |
| Article calculations | No results directory in the new build | All 53 CSV and JSON files reproduced byte for byte |
| Phase and thermal checks | Reconstructed Gibbs energies | Checked 180 liquid records, six regular solid solution cases and two separate approximations to the midpoint predictions |
| Article and supplement | Only the two main TeX documents, figure generator, calculation code and data | All 21 generated TeX tables, six main figures, five SI figures, graphical abstract, Figure 2 preview and both PDFs reproduced byte for byte |
| Separate manuscript ZIP | 29 files extracted outside the checkout | Compiled both documents with three passes each and matched the supplied text and layout with pdftotext |
| Historical code | Separate copies of the archived research | 210 tests in 14 modules and the historical audit completed |
| Final historical series | Earlier studies and the archived code with the entire final results directory excluded | All 305 output files matched by SHA-256, including the forecast tables used by the paper |

The historical replay was performed for the earlier LiCl–KCl revision. The five-binary extension reads its archived inputs and verifies their checksums in the fresh build. The historical replay was interrupted during the design search. The extra stage was rerun from its beginning in the same isolated directory, followed by the final and plots stages. The output comparison included all stages, with no saved final outputs copied into the build. No changes to the historical code were needed.

## Reader checks

Follow the [installation instructions](../README.md). The commands below cover different parts of the record. Use new output directories outside the checkout.

~~~sh
make check
python tools/reproduce.py --exact --output ../paper-check
python tools/replay.py tests ../legacy-tests
python tools/replay.py audit ../legacy-check
python tools/replay.py frontiers-all ../final-series
~~~

Use `make reproduce` for the [documented numerical comparison](RELEASE.md) on a different platform. The stricter command checks bytes as well. The clean article calculation uses saved historical measurements, comparisons and mathematical certificates. The final-series replay regenerates the last study series including these comparisons and certificates from earlier research inputs. It is a separate, longer computation.

A successful run should recover the two saturation temperatures at 40 mol% LiCl, 827.61 and 832.40 K, and the KCl solid amounts at 830 K, 0 and 0.667 mol% of feed. The seven fixed-enthalpy midpoint predictions have RMS and maximum errors of 2.53 and 3.55 K. The [thermodynamic review](THERMODYNAMICS.md) distinguishes numerical agreement from measurement uncertainty.

## Hosted verification

A [GitHub Actions run on x86-64](https://github.com/qshao/molten-salt-design/actions/runs/50657472645) passed the tests and supplied document checks but failed the clean numerical comparison. In the second optimized example of arrest_effect.csv the final-temperature RMS was 1.625084 K compared with 1.620147 K in the reference file. This exceeds the numerical comparison tolerance. The comparison stopped at that difference. Its precise origin and the extent of other differences on x86-64 remain unresolved.

The [ARM64 reference run](https://github.com/qshao/molten-salt-design/actions/runs/50661256459) passed the numerical rebuild, tests and supplied PDF checks. The workflow uses the architecture of the original calculation. No comparison tolerance or experimental uncertainty was enlarged. The strict byte comparison of graphics and PDFs is a separate local check.

## Limits

The checks do not repeat every early search, reconstruct the original measurements or validate every historical digitization. They establish repeatability on the stated system. Different solver, graphics, TeX and operating system versions may produce different bytes. The [GitHub workflow](../.github/workflows/verify.yml) runs the numerical rebuild on push. Manual dispatch also rebuilds the article and SI. Author disclosures, data redistribution rights and release terms remain open as listed in the [submission checklist](../paper/CHECKLIST.md).
