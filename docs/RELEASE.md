# Reproduction and release guide

## Start with a clean copy

When supplied as a Git bundle, clone using `git clone molten-salt-design.bundle molten-salt-design`. A source ZIP can instead be extracted directly. Enter the resulting root and follow the [installation instructions](../README.md). A Linux installation with Python 3.13, bash, GNU coreutils, Make and a C++17 compiler is recommended. Use an ordinary floating-point build without fast math and leave Python assertions enabled. The article build needs pdfLaTeX, Latin Modern, cite, geometry, setspace, microtype, booktabs, caption, hyperref and Poppler's pdftops. Earlier study scripts can need additional TeX Live packages. Once dependencies are installed, the main calculations work offline.

The small verification path needs only Python and mpmath. Install with `python -m pip install .`, then run `python -m saltbounds verify` from the repository root. From elsewhere, pass `--history /absolute/path/to/history`. The conic search additionally requires NumPy, SciPy and Clarabel. Use [requirements-lock.txt](../requirements-lock.txt) for the paper and full reproduction path. After changes to the installed modules, reinstall the package or use an editable install.

## Clean reconstruction

Run `make check` to check the original evidence and installed package and calculate new forecasts. Run `make reproduce` for a fresh reconstruction of the article, or `python tools/reproduce.py --numbers-only` without TeX. The [driver](../tools/reproduce.py) copies the historical inputs, checksum list, sources and tests into a temporary directory. It starts without the supplied results, generated TeX tables, PDFs, or artwork. It uses the copied package source on the Python path. For a retained build, add `--output ../new-run` to the Python command. Use a new directory outside the checkout.

For the full numerical comparison use the reference ARM64 environment. See the [cross-platform check](REPRODUCTION.md#hosted-verification) before interpreting a mismatch in individual optimized examples. The driver compares each CSV and JSON file with its counterpart. By default, numerical differences must satisfy an absolute tolerance of 1e−7 or relative tolerance of 1e−8 in the stored units. Exact counts and structure are also checked. Generated TeX tables and the text extracted from both PDFs with layout preserved must match. Differing graphics bytes are reported. Use `--exact` to require identical bytes throughout. These tolerances describe computation, independent of the experimental uncertainty. The TeX build uses a fixed metadata timestamp to make PDFs repeatable. See [the local verification record](REPRODUCTION.md).

## What is computed

1. `make integrity` validates 3,095 historical files and the upstream source and cycle manifests. Preserve line endings. A failed checksum should be investigated before generating new results. Do not overwrite the reference manifest to make a failure disappear.
2. `make test` runs 56 tests. The checks cover both thermal events, shared references, activity separation and overlap, corrupted inputs and mixed crystals. These include the KCl phase split and LiCl balance, saturation activities, both three-composition entropy tests, Gibbs–Duhem consistency, limiting values, rejected splits, false witness temperatures, missing widths, control scores and thermal stress. `make verify` checks the complete census from JSON, assay cases and the 391-row reference scores. Each accepted design is verified against each omitted composition. Temperatures withheld from a given calculation enter scoring only after certification.
3. `make forecast` generates new multipliers for the selected inputs. It never treats an unsuccessful optimization as a counterexample. Decimal inputs are interpreted as written. A 600–1100 K interval, the two terminal crystals, and a 2 K reading width are specific to this case. The CLI is scoped to the fourteen named inputs. The solver can fail to produce a proof for other subsets. An outer interval is meaningful only if there is an admissible liquid. The all-fourteen witness gives that guarantee for the default problem and its subsets. A new chemical system requires new standards, existence and phase checks.
4. `make revision` regenerates the results directory from the thermodynamic inputs and archived comparisons. It starts with the five binary systems in tools/binaries.py. It runs `tools/revision.py` for the 84 original examples and `tools/experiments.py` for the paired liquids, signed heat capacities, heating paths, calibration and new seven-feed calculation. The target also runs `tools/phase.py` and `tools/verify_slope.py` for the matched enthalpy calculations and the independent checks in S8. The script `tools/saturation.py` repeats the reference, smoothness and common thermometer offset calculations. The command `python tools/matched.py` computes Tables 1 and S19, the transfer residuals and the sensitivity to the preparation composition and earlier arrests in S8. The last two steps reconstruct the two sets of seven midpoint predictions and check the thermodynamic identities, solid equilibria and heat balances. The tests reintegrate all six paired and nine thermal curves. Use `python tools/revision.py --verify-only` to reintegrate the saved curvatures, verify slope and stability conditions and solve phase equilibria again without optimizing. This shorter command checks examples only. The full command also reconstructs and verifies dual bounds. The compositions and temperature mesh for the exploratory search are in `screen()` in `tools/revision.py`.
5. `make paper` recomputes the design table, diagnostics and artwork from the checked proofs and stored outcomes. It runs three LaTeX passes on each document to resolve cross-references and bookmarks. It does not rerun every historical study. Use `python tools/pack_paper.py ../article-sources.zip` for a flat LaTeX archive after building.
6. Run `python tools/check_article.py` after both PDFs are built. This uses Poppler’s `pdftotext`. See the [consistency review](CONSISTENCY.md) for the calculations and limits of the checks.

## Replays

Each `python tools/replay.py TASK OUTPUT` makes a separate copy of the record, sets single-threaded BLAS and runs scripts in their intended working directories. Each copy needs roughly 0.4 GB plus temporary working space. OUTPUT must not exist and must be outside the repository. Use `python tools/replay.py --help` to list tasks. See the [model register](MODELS.md) for the mapping. Each task starts with the upstream frozen evidence. Tasks do not consume another task's output directory.

| Task | How to interpret it |
|---|---|
| tests | Runs the 14 historical unittest modules using separate interpreters. The full set contains 210 tests. |
| audit | Executes saved-evidence checks for cycles 1, 2, 3 and 12, Studies 38 and 39, and the final forecast verifiers. Prior checks can depend on intermediate CSVs. The modular census reads the primary evidence directly. |
| thermal, ordering, planning | Sequential early examples and generation of comparison diagnostics. The thermal task includes the identifiability example and its single hashed aqueous input. |
| exchange38, solids39 and the other named study tasks | Run the study's original shell entry point on the copy. Most produce their own results directory. Reports contain the calibration, parameter counts, rejected expressions and source limitations. |
| cycle1, cycle2, cycle3, cycles4-6, cycles7-9, cycles10-12 | Protocol-specific computations. Some rebuild subdivision trees and can be lengthy. Individual reviews explain the differences between trial restrictions and mathematical exclusions. |
| collective, feasibility, validation | Repeat the data, constructive equilibrium and external-curve checks. Some source extraction scripts were used only for initial curation. The replay uses archived numerical inputs. |
| frontiers-check | Historical verifier sequence for the main result, including the original thermal sensitivity proofs. |
| frontiers-all | Recompute theory, physics, transfer, binary, solids, forecast, extra, final and plots, in that order, starting without the final results tree. Compare every resulting file to the reference by SHA-256. The full experimental history upstream is supplied. |
| frontiers-STAGE | Run one stage using the stored intermediate results. This is useful for investigating an individual result. |

A bitwise comparison can be sensitive to OS, processor, fonts and solver versions. Examine discrepancies before interpreting them. The verifier's inequalities, exact combinatorial counts, unrounded classifications and physical identities take precedence over plotting differences. All manuscripts may carry new PDF metadata on rebuild.

## File-to-claim map

Within [the forecast results](../history/research-cycles/frontiers/results/forecast/), named files have the following roles.

| Claim | Sources |
|---|---|
| Full-table feasibility and eutectic | basinproof.json, basin_checked.csv and [proof notes](../history/research-cycles/frontiers/forecast/BASIN.md) |
| Number and identity of sufficient designs | design_lower24.json and design_other.json, cross-checked by design.py. The earlier design_counts24.csv contains an interim count with 14 unresolved or successful sets. design_complete.csv contains the final six. |
| Midpoint compatibility and equilibrium checks in S8 | [Midpoint curves](../results/midpoint_curves.json), [predictions](../results/midpoint_liquids.csv), [solid solutions](../results/crystal_curves.json) and [audit results](../results/thermodynamics.csv). |
| Figure 6, Tables 4–5 and Section S10 | [Fixed liquid functions and equilibrium calculations](../tools/binaries.py), [eutectic shifts](../results/binary_eutectics.csv), [individual temperatures](../results/binary_liquidus.csv), [source comparisons](../results/binary_sources.csv), [five systems](../results/binary_comparison.csv) and [LiF–KF enthalpies](../results/fluoride_heat.csv). |
| Figure 5 and Section S8 | [Gibbs energy calculations](../paper/figures.py) use [liquids A and B](../results/slope_pairs.json) from Figure 2 and Eqs. 44–45 of [Sangster and Pelton](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=13). The crystal fraction follows from KCl saturation. The change in Gibbs energy follows from the phase balance and independently from integration of the KCl driving force. |
| Figure 1 | basin_curve.csv, basin_interior.csv and basin_checked.csv. The curve uses all fourteen interior readings. |
| Figure 3 and main Table 2 | basin_curve.csv and joint_curve.csv together with the three enthalpies in the [drop calorimetry analysis](../history/research-cycles/frontiers/forecast/DROP.md). The curves are two separate possible Gibbs energies. At 0.582 LiCl the reported quantities are evaluated at common temperatures. |
| Figure S3 and Tables S1–S2 | [Salt activities](../src/saltbounds/activities.py) from the KCl and LiCl saturation conditions. The three-point tests use B10, B8, B7 and B5, B4, B3 respectively. |
| Tables S3–S4 | design_predict24.csv, decision_curve.json and decision_curve.csv, design_complete.csv. decision_checked.csv scores the simultaneous example, which differs slightly from the pointwise midpoint estimates. |
| Figure S2 | opponents.json, opponents_checked.csv and the Gibbs equations. The figure code reevaluates both liquidus roots at 101 positions and checks the central separation. Panel (c) uses kcl_phase_split in activities.py to calculate KCl crystallization from a feed containing 40 mol% LiCl and checks both phase amounts at 830 K. |
| Figure S1 and Table S5 | heat_stress.csv, ninth.csv, across.csv, assay_checked.csv, assay_obstruction.csv and their associated proofs. The two neighboring .549 and .550 additions both work at .001. The table illustrates .550. The verifier prints the slightly tighter .549 option. |
| Table 3, Tables S6 and S16 and Figure S4 | [Examples](../results/examples.csv), [curvatures](../results/curves.json) and [property bounds](../results/properties.csv) generated by [revision.py](../tools/revision.py). The property calculations assume the reported primary salts. |
| Figure 4 and Section S7 | [Paired examples](../results/pairs.csv), [bounds at three meshes](../results/calibration.csv), [B14](../results/B14.csv), [active limits](../results/event_residuals.csv), [common interval reductions](../results/contraction.csv). |
| Tables S7 and S9–S11 and capsule checks | [Latent heat bounds](../results/latent_bounds.csv), [heating paths](../results/latent.csv), [capsule sensitivity and pure estimates](../results/capsule.csv). |
| Table 1a and Table S15 | [Arrest and composition sensitivity](../results/transfer_sensitivity.csv), [Widths](../results/transfer_bounds.csv) and [examples](../results/transfer_examples.csv) for the same thirteen feeds with and without the five transfers. Columns inner and outer are widths in J/mol. |
| Table 1b | [Calculated temperatures](../results/fixed_profile.csv) and [outer bounds](../results/profile_bounds.csv). H fixes the entire enthalpy, HS adds the feed entropy and HSk adds its curvature. The grid for these vectors is the original entry of [saturation_curves.json](../results/saturation_curves.json). |
| Table S19 and sensitivity | [Three heating paths](../results/heat_comparison.csv), [assay sensitivity](../results/local_margins.csv), [transfer errors](../results/transfer_residuals.csv), [reduced transfer residuals](../results/interior.csv) and [curves](../results/matched_curves.json). Reproduce with [matched.py](../tools/matched.py) after rebuilding the source curves. |
| Figure 2, Tables S14 and S18 and Section S8 | [Pair 1](../results/variable_heat.csv), [pairs 2 and 3](../results/slope.csv), [saved curves](../results/slope_pairs.json), [local thermodynamic response](../results/factor.csv) and [arrest sensitivity](../results/arrest_effect.csv). Use the first drop at 250/999, 200 initial segments and the original uncertainty intervals for Table S18. The local equality constraints are in [slope.py](../src/saltbounds/slope.py). The [independent integration](../tools/verify_slope.py) uses only the Python standard library. Run without optimization flags to retain assertions. |
| Table S17, Figure S5 and Sections S7–S8 | [Recalculation](../tools/saturation.py) produces [saturation and phase amounts](../results/saturation.csv), [curves](../results/saturation_curves.json), [shared thermometer offsets](../results/temperature_offset.csv), [alternative KCl reference](../results/pellet.csv) and [curvature sensitivity](../results/factor_sensitivity.csv). |
| Tables S12 and S13 | [Thermal extrapolation](../results/thermal_paths.csv) and [bounds and scores for the seven omissions](../results/joint_design.csv). |
| Calorimetry and solid sensitivity | [Contrasts](../results/heat_contrasts.csv), [shifted standards](../results/standards.csv), [mixed solids](../results/crystals.csv) and [terminal checks](../results/terminal.csv). |
| Activity calculations | [Exploratory grid](../results/screen.csv) and [calculated isotherms](../results/isotherms.csv). Only properties.csv supplies the reported bounds for the selected candidate. |
| Table S8 | control_scores.csv, across_scores.csv, [independent recalculation](../results/historical.csv). Set 1 and single omissions used different training sizes. |
| Independent onset, thermal and transfer challenges | [onset](../history/research-cycles/frontiers/forecast/INL.md), [calorimetry](../history/research-cycles/frontiers/forecast/DROP.md), [five binary series](../history/research-cycles/frontiers/forecast/README.md), [Dixon sections](../history/research-cycles/validation/README.md) |

## Reading the new calculations

All compositions are mole fractions of LiCl. Index 0 denotes KCl and 1 denotes LiCl in the solid or component columns. In properties.csv and examples.csv, x and T indicate the selected activity objective. H582 is the integral mixing enthalpy in J/mol at 0.582. The partial heat and excess entropy are in J/mol and J/(mol K). A blank event_width means final melting alone. A true shift moves the two fusion zeros to the observed pure temperatures. In shared cases, Kref and Liref give displacements in units of the respective pure transfer widths. Direction −1 seeks a low activity and +1 seeks a high activity. The two curves in the last two rows of Table 3 have mode shared, L = 12, event_width = 2, x = 0.582. The property bounds are conservative. Individual endpoints can come from different liquids.

The mode names fixed, free, printed, prose and shared select the prescribed heat, unconstrained variable heat, printed intervals, alternate prose values and common-reference transfers, respectively. Each stored vector contains one field for fixed heat or two fields otherwise. Each field begins with its curvature at zero followed by its slope in every grid segment. Entropy comes first and enthalpy second, in the units in SI Section S5. The last two vector entries are the pure reference coordinates, unused outside the shared case.

The [properties module](../src/saltbounds/properties.py) constructs inequalities and checks the continuous kernels. The [scenarios module](../src/saltbounds/scenarios.py) independently integrates numerical examples. The [crystals module](../src/saltbounds/crystals.py) repeats the 40 mol% omission with terminal solubility. The historical scores remain on their original basis. Recomputing the new results does not change the prior archive.

The [decision calculations](../src/saltbounds/decisions.py) use the last-crystal column in [the input table](../src/saltbounds/basin.csv) only at retained compositions. The original measurement census enumerates assignments. In [pair_curves.json](../results/pair_curves.json) the shared-transfer fields use the slope convention above. The train list names the selected feeds. Only the calibration and B11 cases use both events. In pairs.csv, T is the liquidus at 0.582 for calibration, 0.400 for B11 or 0.800 for set1. The solid fraction at 830 K is mol/mol of feed. In calibration.csv the limits apply to the linear combinations in S7. Only the unconditioned row directly bounds the heat itself. The Li displacement row is dimensionless.

The [thermal module](../src/saltbounds/thermal_path.py) integrates the nodal basis independently. [thermal_curves.json](../results/thermal_curves.json) stores both curvatures at every knot followed by the pure displacement coordinates. The fixed heat uses its analytical curvature and two unused zero coordinates. Here c multiplies x(1−x) in the excess heat capacity in J/(mol K). Only cases marked both use earlier events. The [fusion module](../src/saltbounds/fusion_tests.py) implements the Taylor enclosure and mole balance. The first and total energy columns in latent.csv are per mole or gram of initial feed as labeled. Run `python tools/experiments.py` on its own after installing the package to regenerate this round from the supplied curves.json.

## Code boundaries and audit trail

The composition x is the mole fraction of the first salt in each listed binary, LiCl in the detailed LiCl–KCl study. Temperatures are in kelvin and enthalpies in J/mol unless explicitly scaled. The archived input table stores KCl mole percent and Celsius. `data.py` converts at ingestion. `thermo.py` owns constants and interval drives. The activities module translates coexistence temperatures into neutral salt activities and reduced partial excess entropies. `kernels.py` handles exact integrals. `moments.py` and `search.py` propose candidate inequalities. `certificates.py` checks them. `witness.py` verifies actual stable liquids. `design.py` verifies set coverage. `metrics.py` scores outcomes. No module imports a historical script. The modular method draws on the archived forecast scripts named moments, certify_basin, check_every, check_opponents, design and their associated checks.

The static inventory is regenerated by `python tools/inventory.py`. Its structural hashes depend on the Python AST version. In history/, the original Ruff diagnostic selection was

~~~bash
ruff check --no-cache --select F821,F811,F841,E722,F601,F602,F631,F634,B006,B008,B011,B023,B904 --output-format concise mathematical-thermodynamics research-plan research-cycles
~~~

The historical scan reports findings. Run it with `--isolated` if an enclosing Ruff configuration excludes the archive. Use `ruff check src tests tools paper` for the refactored code. `make catalog` reindexes tables and refreshes the manifest, so reserve it for intentionally revised snapshots. Historical notes may refer to third-party pages, earlier archives, or adjacent projects outside the release. The source code, numerical inputs and linked model register are the supported routes to the calculations. This snapshot contains the molten-salt research line and its necessary inputs. It excludes the independent aqueous model campaign and polymer project.

## Prepare the GitHub upload

Use the Git checkout on the main branch. The standalone article ZIP is for the journal. The source ZIP contains a single snapshot. The Git bundle preserves the commit history. Keep all three archives outside the repository.

Before public distribution, review [source attribution](../NOTICE.md), the [author checklist](../paper/CHECKLIST.md), the proposed visibility and whether the full history can be shared. The repository currently specifies no public license. For a new remote, confirm the owner and create an empty destination. For the existing private repository, fetch and review the main branch before pushing.

### Verify and publish a bundle

In a new directory containing the four release files, run the following commands. Skip the clone step when using the original checkout.

~~~bash
sha256sum -c molten-salt-release.sha256
git clone molten-salt-design.bundle molten-salt-design
cd molten-salt-design
git fsck --strict
git log -1 --oneline
git remote -v
~~~

A bundle clone has a local file as its origin. For that clone, replace OWNER and REPOSITORY and set the destination with the following command.

~~~bash
git remote set-url origin https://github.com/OWNER/REPOSITORY.git
~~~

For the original checkout with no origin, use the following command instead.

~~~bash
git remote add origin https://github.com/OWNER/REPOSITORY.git
~~~

After checking the destination and approving distribution, preview the push, then publish.

~~~bash
git remote -v
git push --dry-run origin main
git push -u origin main
git rev-parse HEAD
git ls-remote origin refs/heads/main
~~~

The last two commit identifiers should agree. If the destination already contains commits, review them before proceeding. Avoid force pushes. Open the paper and supplement on GitHub and inspect the [verification workflow](../.github/workflows/verify.yml). Pushes and pull requests check the PDFs and repeat the numerical calculations. A manual run also regenerates the figures and documents. The [repository](https://github.com/qshao/molten-salt-design) is private. The manuscript and Section S9 cite [the calculation revision](https://github.com/qshao/molten-salt-design/tree/550bd5a3d0877bd8d6e5f8655f23e10aeb7b67f4). Keep the access statements current if the visibility changes.

### Recreate the release files

Use the [pinned environment](../README.md#reproduce-the-paper) with Git, Bash, GNU coreutils, unzip and Poppler. Start at the root of a clean main branch. The output directory must be new and outside the checkout.

~~~bash
make reproduce
bash tools/package_release.sh ../molten-release
~~~

The [packaging script](../tools/package_release.sh) verifies the historical checksums, article values, Git objects and archived PDFs. It exports the main branch and the standalone manuscript sources, then creates a checksum file. It makes no network requests. To rebuild the two documents separately, extract the article ZIP and run pdfLaTeX three times on each of manuscript.tex and supporting.tex in the extraction directory.
