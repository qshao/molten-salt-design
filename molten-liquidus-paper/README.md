# Constraints on salt activities from liquidus temperatures in molten alkali halide mixtures

Qing Shao, Department of Chemical and Materials Engineering, University of Kentucky

[Manuscript](manuscript.pdf) · [Supporting information](supporting.pdf) · [Graphical abstract](graphical.pdf) · [Reproducing the DFT calculations](DFT.md)

The paper asks how much salt activities must change to account for the liquidus while preserving the eutectic and the mixing enthalpy. The two fluoride melts require similar increases in NaF activity at very different compositions. The [activity bounds](activity_limits.pdf) use the Sangster–Pelton enthalpies. The sharp fall in the mean thermodynamic factor in NaF–RbF depends on adopting the Sangster–Pelton eutectic. The Oak Ridge eutectic also permits an increase.

## The two models

- [SEAM](manuscript.pdf#page=15) describes strain and entropy in alkali halide melts. Contact energies and restrictions on local motion enter a single Gibbs energy.
- [DFT-SEAM](manuscript.pdf#page=21) extends SEAM using local electronic forces and contact distances. Four melts use embedded ion groups. NaF–CsF uses a distance ratio obtained from isolated rings and a different entropy expression. Calorimetry constrains the two lithium melts.

## Liquidus temperatures

[Individual measurements and calculations](results/paper_temperatures.csv) · [RMS and largest absolute deviations by melt](results/paper_summary.csv) · [Published calculations](literature/README.md)

| Model | RMS (K) | Maximum (K) |
|---|---:|---: |
| DFT-SEAM (ours) | 5.20 | 9.96 |
| SEAM (ours) | 8.39 | 27.34 |
| Sangster–Pelton | 12.43 | 37.13 |
| FTsalt diagrams | 11.28 | 34.87 |

All rows use the same 56 measured temperatures at reported compositions. The FTsalt values were read from diagrams and are approximate. The largest improvement over SEAM occurs for NaF–CsF. SEAM gives smaller deviations in the two chlorides. The phase diagrams guided model development and source selection. The activity bounds use hypothetical temperature half-widths from 5 to 30 K. The 10 K example has no special standing as a standard of accuracy. [Activity and sensitivity calculations](activity_response.py) reproduce pages S25 and S26. Individual experimental uncertainties are available only for LiCl–KCl.

[Table 1](manuscript.pdf#page=8) gives the counts and rationale by melt. The [source decisions](results/order_decisions.csv) identify each retained observation in the ordered column. The source ledger preserves all 104 distinct observations and a second transcription of ten of them. The paper uses the more recent Lipkina and Basin series and excludes both members of two unresolved pairs in NaF–RbF. Only [paper_data.py](paper_data.py) defines the final temperature tables. Other files, including the original included_in_article field, document earlier calculations. The internal names candidate and DFT-informed refer to DFT-SEAM. For the article comparisons in the literature files use the ordered rows.

## Reproduction

For the complete article calculation use Python 3.13 with the pinned packages, Bash and a LaTeX distribution providing pdflatex, Latin Modern, microtype, setspace, cite, caption, booktabs, titlesec, needspace, placeins, etoolbox and hyperref. The original run used Python 3.13.11. Check the supplied files before regenerating them.

    sha256sum --quiet -c SHA256SUMS
    python3.13 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    bash run.sh

No remote service, commercial database or molecular simulation is needed for the calculation. The scripts run offline once dependencies are installed. To typeset only, run `bash build.sh manuscript supporting`. Different numerical libraries, TeX installations and fonts can affect final digits and file hashes. The verification in check.py works with rounded values and explicit tolerances.

The run includes historical calculations to verify the provenance of inputs. The two paper CSV files above contain the final comparisons. The script [dft_replay.py](dft_replay.py) independently reconstructs the electronic coefficients from recorded energies and gradients. A fresh electronic run is optional. Follow [DFT.md](DFT.md) for exact commands.

## Original records and reuse

The ZIP includes the DFT study and two earlier study archives under provenance. Unpack separately to inspect the original derivations, data sources, and generation scripts. The default run reconstructs the five liquid Gibbs energies from archived inputs and solves the phase equilibria again. The underlying electronic calculations and digitized measurements are supplied as inputs. The historical studies have their own instructions. The package builder verifies the identity of every inputs CSV and the calculator data and historical numerical functions against those records. The proposed SEAM equation is checked separately.

- molten-activity.zip contains molten-variational/theory.md, the thermodynamic and stability calculations, and original study records. See molten-activity/sources.md and molten-salt-design/history/mathematical-thermodynamics/overlap36/sources.md for observation provenance. The variational results supply range, shapes, caloric, pair_certificates, joint_stress, continuum and extremal_summary.
- molten-comparison.zip contains the extraction record in molten-comparison/sources.md, source hashes, scripts and separate comparison tables. Its results supply predictions, scores, tails, robustness and chart_shifts. Retain source notices. Third-party content remains subject to its original rights.

## Before journal submission

The author should verify the proposed interpretation, source assignments and AI disclosure, check for overlap with the earlier manuscript, and provide current correspondence details, funding, conflicts of interest and an approved data location. The [project repository](https://github.com/qshao/molten-salt-design) hosts the calculation records. The manuscript is a research draft.

## Supporting calculations on S27–S31

- [Eutectic and enthalpy sensitivity](reference_sensitivity.py) recalculates [both reference states](results/eutectic_effect.csv) without changing the DFT-SEAM comparisons.
- [Mechanism tests](mechanism_tests.py) reconstruct the [association example](results/association_example.csv), remove the [shared-site entropy](results/sharing_effect.csv) and vary the [thermal interpolation](results/thermal_effect.csv). The alternative surfaces receive numerical stability checks on a grid.
- [Geometry and experimental record](supporting.pdf#page=30) gives the DFT procedure and the source-specific NaF–RbF comparison. The activity bounds and model deviations use different calculations. Only the latter compare calculated temperatures with the 56 selected measurements.
