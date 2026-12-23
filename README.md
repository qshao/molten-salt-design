# Molecular thermodynamics of molten alkali halides

**Qing Shao** · Department of Chemical and Materials Engineering, University of Kentucky

[Salt activities and liquidus temperatures](#constraints-on-salt-activities-from-liquidus-temperatures-in-molten-alkali-halide-mixtures) · [Crystallization and interactive phase diagrams](#excess-entropy-and-calorimetric-constraints-on-crystallization-in-molten-alkali-halide-mixtures)

## Constraints on salt activities from liquidus temperatures in molten alkali halide mixtures

[Manuscript](molten-liquidus-paper/manuscript.pdf) · [Supporting Information](molten-liquidus-paper/supporting.pdf) · [Stability proof audit](molten-liquidus-paper/STABILITY_AUDIT.md) · [Calculations and data](molten-liquidus-paper/README.md)

**How much must salt activity change to account for the observed liquidus?** With the eutectic and enthalpy of mixing fixed, each liquidus temperature restricts the partial molar excess entropy of the crystallizing salt. Equation 8a gives the condition under which a liquid with positive Gibbs energy curvature can attain the least variation allowed by those restrictions.

**The choice of eutectic changes what the liquidus tells us.** In NaF–RbF, the Sangster–Pelton eutectic and mixing enthalpy require the mean thermodynamic factor to fall sharply between the first two NaF intervals for the illustrative temperature ranges. The Oak Ridge eutectic allows it to rise. In NaF–CsF, the measurements of Lipkina et al. require increased NaF activity farther from the eutectic. [Sensitivity calculations](molten-liquidus-paper/supporting.pdf#page=27)

[![Five binary liquidus diagrams and the NaF–CsF comparison](molten-liquidus-paper/figure1.png)](molten-liquidus-paper/figure1.pdf)

**DFT-SEAM** extends the Strain and Entropy in Alkali Halide Melts model (SEAM) using local forces and contact distances from density functional theory. The composition dependence of the entropy in NaF–CsF accounts for nearly all the improvement over SEAM. The liquidus alone cannot establish the proposed mechanism of coupled ionic motion.

| Model | RMS deviation (K) | Largest absolute deviation (K) |
|---|---:|---:|
| DFT-SEAM (ours) | 5.20 | 9.96 |
| SEAM (ours) | 8.39 | 27.34 |
| Sangster–Pelton | 12.43 | 37.13 |
| FTsalt diagrams, approximate | 11.28 | 34.87 |

All four calculations use the same 56 temperatures in five melts. The [source record](molten-liquidus-paper/results/order_decisions.csv) documents the retrospective selection from 104 distinct readings. We used the more recent Lipkina and Basin series and omitted both members of two unresolved pairs in NaF–RbF. The paper discusses the conflicting observations. The temperature intervals used to explore activity bounds are illustrative.

[Individual temperatures](molten-liquidus-paper/results/paper_temperatures.csv) · [Deviations by melt](molten-liquidus-paper/results/paper_summary.csv) · [DFT calculations](molten-liquidus-paper/DFT.md) · [Published comparisons](molten-liquidus-paper/literature/README.md)

### Reproduce the liquidus study

With the research environment installed, run `make check-liquidus` to verify the supplied files and numerical results. The [reproduction instructions](molten-liquidus-paper/README.md#reproduction) cover the full calculation, figures and PDFs. The scripts use archived electronic energies and gradients so the calculation can run offline.

## Excess Entropy and Calorimetric Constraints on Crystallization in Molten Alkali Halide Mixtures

[![When do molten salts crystallize? Explore five binary phase diagrams.](site/preview.png)](https://github.com/qshao/molten-salt-design/raw/refs/heads/main/site/index.html)

**[Download the interactive page](https://github.com/qshao/molten-salt-design/raw/refs/heads/main/site/index.html)** and open it in a browser. Select one of five mixtures to compare the calculated liquidus curves, eutectic shifts and literature readings. In the separate LiCl–KCl example, vary the temperature from 822 to 838 K and follow KCl precipitation. The page works offline without installing Python. [Page source and calculations](site/README.md)

[Manuscript](paper/manuscript.pdf) · [Supporting Information](paper/supporting.pdf) · [Figures and source](paper/README.md) · [Research history](docs/MODELS.md) · [Reproduction guide](docs/RELEASE.md) · [Citation](CITATION.cff)

## How closely does the enthalpy of mixing constrain crystallization?

Two liquid models for LiF–KF predict eutectic temperatures just 0.34 K apart. At equal proportions of LiF and KF, their liquidus temperatures differ by 11.18 K. Both use the same mixing enthalpy at every composition. At the eutectic both salts are saturated and the temperature responds to the change in molar entropy. Along a single branch at fixed composition, the partial molar entropy of the crystallizing salt controls the shift.

We compared LiCl–KCl, LiF–KF, NaCl–CsCl, NaF–CsF and NaF–RbF using the same change to each assessed entropy function. Only NaCl–CsCl shows a reduction in both RMS and maximum deviations when the asymmetric contribution is retained. The comparison includes overlapping literature sources and gives no guarantee of prediction within 10 K.

[Figure 6](paper/figure6.pdf) · [Five liquidus calculations](results/binary_comparison.csv) · [Eutectic shifts](results/binary_eutectics.csv) · [101 readings](results/binary_liquidus.csv) · [LiF–KF calorimetry](results/fluoride_heat.csv)

## When does KCl crystallize from LiCl–KCl?

Molten salts serve as heat transfer fluids and electrorefining electrolytes. A few kelvin can determine whether a circulating salt remains liquid. We studied the LiCl–KCl solvent at a composition where KCl is the first solid to form on cooling.

Two models of molten LiCl–KCl give the same enthalpy of mixing at every composition. At 40 mol% LiCl they also agree on the molar Gibbs energy and thermodynamic factor. Their excess entropy curves have different slopes. The resulting difference in the partial molar excess entropy of KCl changes which phases each model predicts at 830 K.

| Calculated property at 40 mol% LiCl | Liquid A | Liquid B |
|---|---:|---:|
| Partial molar excess entropy of KCl, J/(mol K) | −0.14495 | −0.30117 |
| KCl crystallization driving force at 830 K, J/mol KCl | −64.83 | +64.83 |
| Liquidus temperature, K | 827.61 | 832.40 |
| Crystalline KCl at 830 K, mol% of feed | 0 | 0.667 |

We withheld the 40 mol% sample and used melting observations for thirteen other mixtures and five calorimetric transfers. The withheld liquidus of **826.15 ± 2 K** supports a homogeneous melt at 830 K. The 4.79 K separation is an attainable difference between two constructed models under the paper's assumptions, including pure crystals and zero excess heat capacity. It does not estimate typical prediction error.

[![Excess entropy, thermodynamic factor and KCl crystallization driving force in liquids A and B](paper/figure2.png)](paper/figure2.pdf)

### Trace the result

| Question | Start here |
|---|---|
| Which measurements were used? | [Melting data](src/saltbounds/basin.csv) · [Calorimetry](history/research-cycles/frontiers/forecast/DROP.md) · [Sources and reuse](NOTICE.md) |
| How do I recover the values above? | [Liquidus and phase fractions](results/saturation.csv) for the two original rows · [Partial properties](results/slope.csv) for the fixed local pair at mesh 200, first transfer 250/999, scale 1 · [Independent check](docs/THERMODYNAMICS.md) |
| How much does calorimetry constrain the prediction? | [Table 1 calculations](results/transfer_bounds.csv) · [Findings, sensitivity and transfer errors](docs/RESULTS.md) |
| Which earlier models were tried? | [Study guide](docs/MODELS.md) · [Original model scores](docs/model_scores.csv) · [Code review](docs/REVIEW.md) |

## Reproduce the crystallization study

The reference calculations use Ubuntu 24.04 on ARM64, Python 3.13 and GNU Make. The [reproduction record](docs/REPRODUCTION.md) describes a difference observed on x86-64. Run these commands from the repository root. Installation needs the pinned packages from the Python package index or a local wheel directory. The calculations then run offline.

~~~bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-build-isolation --no-deps .
python -m pip check
make check
~~~

For a complete fresh calculation, choose one command.

| Command | What it does |
|---|---|
| `python tools/reproduce.py --numbers-only` | Recompute all 53 article results in an empty directory and compare with the supplied CSV and JSON files. No TeX installation is needed. |
| `make reproduce` | Also regenerate the tables, artwork, manuscript and Supporting Information. Check values and compare the text and layout of both PDFs. |
| `python tools/reproduce.py --exact --output ../salt-rebuild` | Keep a fresh copy in a **new** directory outside the repository and require byte-for-byte agreement, including graphics and PDFs. Use the reference environment for this check. |

The paper builds require pdfLaTeX, Latin Modern and Poppler. On Ubuntu the relevant packages are `texlive-latex-extra texlive-fonts-recommended lmodern poppler-utils`. Allow about 0.5 GB for the temporary calculation. All three commands leave the supplied research files unchanged.

The [reproduction record](docs/REPRODUCTION.md) lists the expected outputs. The seven predictions printed by `make check` are a separate test reported in the Supporting Information. To check the central comparison directly, run `python tools/check_article.py` with Poppler installed. It checks the supplied tables, thermodynamic identities and PDF contents.

The paper uses archived input measurements and calculations from the prior studies. To repeat the final series from the earlier inputs, run `python tools/replay.py frontiers-all ../molten-rebuild` with a C++17 compiler and an unused destination. The [reproduction guide](docs/RELEASE.md) distinguishes this longer calculation from the article rebuild.

## Repository contents

| Location | Contents |
|---|---|
| [molten-liquidus-paper](molten-liquidus-paper/) | Salt activity manuscript and supplement, stability analysis, calculator, inputs, results, figures and source archives |
| [src/saltbounds](src/saltbounds/) | Installable Python modules for data conversion, phase drives, curvature integration, moment constraints, solver proposals, independent checks, counterexamples, fixed designs and scoring |
| [tests](tests/) | Physics identities, numerical regression, uncertainty, rejection of corrupted proof data, strict error thresholds and historical reference scores |
| [results](results/) | Reconstructed properties, calorimetry, screening, phase splits, transfer checks and numerical examples for the revision |
| [paper](paper/) | Article and SI, LaTeX source, numerical tables, figures in PDF and EPS, graphical abstract, [submission notes](paper/CHECKLIST.md) |
| [docs](docs/) | [Model and experiment guide](docs/MODELS.md), [model labels](docs/models.csv), [score rows](docs/model_scores.csv), [table index](docs/tables.csv), [audit inventory](docs/audit/inventory.csv) |
| [history](history/) | Preserved study code, inputs, figures, reports and candidate outcomes. Original paths and conventions remain intact. Run through the isolated driver to avoid changing evidence. |
| [tools](tools/) | Reproduction, thermodynamic checks, study indexing and release packaging |

## Citation and reuse

Cite the relevant manuscript by Qing Shao, University of Kentucky (2026), using the title above. Include the Git commit used for your calculation. [CITATION.cff](CITATION.cff) lists both research manuscripts.

See [source attribution and reuse](NOTICE.md) for the status of the software, manuscript and experimental data. The calculations illustrate equilibrium thermodynamics and do not establish operating limits for equipment.
