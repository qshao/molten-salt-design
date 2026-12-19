# What the LiCl–KCl liquidus reveals about salt activities and the thermodynamics of mixing

[Research article](paper/manuscript.pdf) · [Supporting information](paper/supporting.pdf) · [Review responses](docs/REVISION.md) · [Research record](docs/MODELS.md) · [Code review](docs/REVIEW.md) · [Reproduction guide](docs/RELEASE.md)

**What can both melting events tell us?** Two stable LiCl–KCl liquids reproduce all 14 earlier events and all 14 final temperatures to within 2 K, allowing shared uncertainties in the pure calorimetric references. At 58.2 mol% LiCl, their enthalpies of mixing differ by 1.04 kJ/mol and their KCl activities at 900 K are 0.19277 and 0.21774. These are numerical examples, with several errors near the limit. The two pure endpoints and a later independent onset remain in disagreement. [Table 3](paper/manuscript.pdf#page=22) shows how the result depends on the heat data and [Figure 5](paper/figure5.pdf) examines potential activity measurements.

**With final melting alone, a liquidus can be reproduced by two very different descriptions of mixing.** At the unmeasured composition of 58.2 mol% LiCl two other stable Gibbs energies give liquidus temperatures within 0.034 K of each other. Their enthalpies of mixing differ by 0.63 kJ/mol. Near melting the difference in excess entropy almost cancels the enthalpy difference. At 900 K the two descriptions predict KCl activities of 0.2280 and 0.2136.

See [the thermodynamic comparison](paper/figure2.pdf), [the partial entropy test](paper/figure3.pdf) and [the equilibrium calculations](src/saltbounds/activities.py). The article separates observations from assumptions about heat of mixing, crystal composition and temperature dependence.

**A measurement at 40 mol% LiCl matters even if all thirteen other temperatures are known.** Two stable Gibbs energies agree with those thirteen measurements and predict liquidus temperatures 21.81 K apart. At 830 K one predicts a fully liquid binary melt and the other predicts 2.11 mol% solid KCl. [Figure 4](paper/figure4.pdf) compares these predictions with the omitted liquidus interval. On this particular table, seven well-chosen inputs can suffice for the other seven feeds.

![A stable reconstruction, observed errors and conditional allowances](history/research-cycles/frontiers/design.png)

The design result assumes a stable homogeneous liquid, pure terminal solids, ordinary melting, fixed pure standards, the specified mixing heat, exact feeds, bounded ±2 K measurement errors and a Lipschitz ceiling of 24 on dimensionless entropy curvature. The design comparison is retrospective. Its bounds are conditional on the values actually recorded at the selected inputs. No experiments or new molecular dynamics are required to repeat the calculation.

| Evaluation | Points | RMS (K) | Worst (K) | Absolute error <10 K |
|---|---:|---:|---:|---:|
| Selected seven withheld from Basin et al. | 7 | 2.53 | 3.55 | 7 |
| Same series, one withheld at a time | 14 | 3.21 | 5.81 | 14 |
| Transfer from the selected seven to historical markers | 21 | 10.26 | 27.54 | 15 |
| Study 38 on the separate historical panel | 391 | 15.16 | 60.31 | 245 |
| Project Sangster–Pelton on the same panel | 391 | 18.26 | 97.94 | 256 |

Only three of the seven selected midpoint estimates fall within the stated ±2 K width. Both pure standards miss that width. The 391-record benchmark mixes event types. No compact equation met the pointwise target across the project. The many numerical variables used to certify existence and exclusion are outside the compact equation competition. These calculations do not establish operating limits for nuclear or other equipment.

## Reproduce the main calculation

Linux, CPython 3.13, Git and GNU Make are the reference environment. From the repository root run

~~~bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install --no-deps .
make integrity test verify forecast
~~~

The verifier checks the original liquid examples and dual inequalities without running an optimizer. It should report six sufficient seven-input sets, none smaller, and a largest radius of approximately 8.695 K including error on the new reading. The last target regenerates conic proposals and checks them using only the revealed temperatures. Different solvers can give small differences in conservative enclosure endpoints. The tests allow 0.0001 K midpoint differences.

~~~bash
python -m saltbounds predict --inputs B3 B4 B7 B10 B11 B12 B14
python tools/replay.py audit ../molten-audit
python tools/replay.py frontiers-all ../molten-rebuild
make revision paper
~~~

The last command regenerates the activity bounds, shared calorimetry, screening calculations, two-event examples and the paper. For a shorter check of the 84 saved examples use `python tools/revision.py --verify-only`. The first example chooses another sufficient design. The next two commands require new directories, each outside the checkout. The audit rechecks historical evidence. The full final-series replay omits all saved final-series results before recomputing them. Install a C++17 compiler for the latter, plus TeX Live and Poppler for the article. See the [guide](docs/RELEASE.md) for the distinctions between archived evidence, tests, simulations of possible liquids and fresh predictions.

## Navigate the repository

| Location | Contents |
|---|---|
| [src/saltbounds](src/saltbounds/) | Installable Python modules for data conversion, phase drives, curvature integration, moment constraints, solver proposals, independent checks, counterexamples, fixed designs and scoring |
| [tests](tests/) | Physics identities, numerical regression, uncertainty, rejection of corrupted proof data, strict error thresholds and historical reference scores |
| [results](results/) | Reconstructed properties, calorimetry, screening, phase splits, transfer checks and numerical examples for the revision |
| [paper](paper/) | Article and SI, LaTeX source, numerical tables, figures in PDF and EPS, graphical abstract, [submission notes](paper/CHECKLIST.md) |
| [docs](docs/) | [Model and experiment guide](docs/MODELS.md), [model labels](docs/models.csv), [score rows](docs/model_scores.csv), [table index](docs/tables.csv), [audit inventory](docs/audit/inventory.csv) |
| [history](history/) | Preserved study code, inputs, figures, reports and candidate outcomes. Original paths and conventions remain intact. Run through the isolated driver to avoid changing evidence. |
| [tools](tools/) | Replay, table indexing, static inventory and manuscript packaging |

## Sources and release status

Primary data come from [Basin et al.](https://doi.org/10.1134/S003602360809026X) and the pure standards and heat assumption from [Sangster and Pelton](https://doi.org/10.1063/1.555803). Other sources are linked in the paper, [data ledger](history/mathematical-thermodynamics/overlap36/sources.md) and study-specific notes. Retain source attribution when interpreting digitized figures or derived tables. The historical control is a project implementation of the assessment. The authors have not assigned a public software or data license. Confirm rights for the code, archived inputs and third-party material before external distribution. No public repository URL or permanent identifier has been assigned.
