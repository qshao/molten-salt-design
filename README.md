# Enthalpy of Mixing and KCl Crystallization in Molten LiCl–KCl

[Research article](paper/manuscript.pdf) · [Supporting information](paper/supporting.pdf) · [Thermodynamic checks](docs/THERMODYNAMICS.md) · [Consistency review](docs/CONSISTENCY.md) · [Revision notes](docs/MATCHED.md) · [Research record](docs/MODELS.md) · [Code review](docs/REVIEW.md) · [Reproduction guide](docs/RELEASE.md)

**How closely does the enthalpy of mixing constrain KCl crystallization in molten LiCl–KCl?** At 830 K and 40 mol% LiCl the reported liquidus of 826.15 ± 2 K favors a homogeneous liquid. We removed this sample from the calculation and used both melting events at thirteen other compositions and five calorimetric transfers. Two liquid models stable against demixing share an identical mixing enthalpy curve. Their Gibbs energies and curvatures coincide at the omitted composition. A difference of 0.156 J/(mol K) in partial KCl excess entropy changes the predicted liquidus from 827.61 to 832.40 K. At 830 K the first melt remains liquid and the second contains 0.67 mol% solid KCl. [Figure 2](paper/figure2.pdf) shows the entropy slopes and the KCl chemical potential difference.

[Figure 5](paper/figure5.pdf) compares the predicted crystallization of KCl in A, B and the [Sangster and Pelton assessment](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=13). In B the initial driving force is 64.83 J/mol of KCl. Crystallization lowers the Gibbs energy by 0.217 J/mol of feed as the remaining melt approaches saturation. The [consistency review](docs/CONSISTENCY.md) gives the three equilibrium amounts and the two calculations of the Gibbs energy change.

[Table 1a](results/transfer_bounds.csv) compares the same thirteen feeds with and without the five transfer constraints. At 830 K the transfers narrow the allowed width of the KCl chemical potential by about 11–13% at L = 12, falling to about 2–5% at L = 24. At L = 12 the largest driving force for precipitation falls by about 54–64 J/mol, while the lower limit rises by 18–21 J/mol. The [sensitivity calculations](results/transfer_sensitivity.csv) separate the effects of the first transfer composition and the earlier thermal arrests. The widths describe variation among admissible calculations. They carry no probability interpretation.

[Table 1b](results/fixed_profile.csv) keeps one complete enthalpy curve throughout. The demonstrated temperature separation falls from 8.06 K to 4.79 K when the local entropy is fixed. Adding its curvature leaves the separation unchanged to the reported precision. The [earlier pairs](results/slope.csv) in Table S18 illustrate the role of the chosen curve. All three [mixture residuals](results/transfer_residuals.csv) for A and B lie close to the allowed limits. [Table S19](results/heat_comparison.csv) distinguishes the first event from complete melting at 59.5 mol% LiCl.

**Effect of the calorimetric references.** With all fourteen feeds, two reconstructions using different pure-salt transfers differ by 1.043 kJ/mol in their enthalpy of mixing at 58.2 mol% LiCl. Almost all that difference comes from the transfers. Requiring identical pure references bounds the difference below 0.139 kJ/mol. This calculation assumes pure terminal crystals, the reported last crystals, exact compositions, ±2 K for each event, zero excess heat capacity and dimensionless curvature variation limits of 12 on both fields.

The [sensitivity calculations](results/saturation.csv) for Table S17 repeat the comparison after shifting the pure melting points, reducing changes in curvature slope, or allocating 0.10 K of the tolerance to a common thermometer offset. The two outcomes persist in these examples. Allocating 0.25 K to the common offset with 1.75 K per reading makes the joint assumptions incompatible ([calculation](results/temperature_offset.csv)). These allocations are hypothetical.

The full series with both melting events and shared references gives eutectic fusion heats of 15.634–16.951 kJ/mol, above historical estimates. Allowing a modest excess heat capacity can remove the [activity separation](paper/figureS4.pdf) in a separate final-melting comparison. The pure endpoints and a later independent onset still disagree. [Consistency review](docs/CONSISTENCY.md) · [Revision notes](docs/MATCHED.md) describe the alternatives, tests and remaining uncertainties.

**With final melting alone, a liquidus can be reproduced by two very different descriptions of mixing.** At the unmeasured composition of 58.2 mol% LiCl two other stable Gibbs energies give liquidus temperatures within 0.034 K of each other. Their enthalpies of mixing differ by 0.63 kJ/mol. Near melting the difference in excess entropy almost cancels the enthalpy difference. At 900 K the two descriptions predict KCl activities of 0.2280 and 0.2136.

See [the thermodynamic comparison](paper/figure3.pdf), [the partial entropy test](paper/figureS3.pdf) and [the equilibrium calculations](src/saltbounds/activities.py). The article separates observations from assumptions about heat of mixing, crystal composition and temperature dependence.

**The original fixed-heat calculation uses only the thirteen other final readings.** Two stable Gibbs energies agree with those thirteen measurements and predict liquidus temperatures 21.81 K apart. At 830 K one predicts a fully liquid binary melt and the other predicts 2.11 mol% solid KCl. [Figure S2](paper/figureS2.pdf) compares these predictions with the omitted liquidus interval. On this particular table, seven well-chosen inputs can suffice for the other seven feeds.

![A stable reconstruction, observed errors and conditional allowances](history/research-cycles/frontiers/design.png)

The original minimum-count result assumes a stable homogeneous liquid, pure terminal solids, ordinary melting, fixed pure standards, the specified mixing heat, exact feeds, bounded ±2 K measurement errors and a Lipschitz ceiling of 24 on dimensionless entropy curvature. The design comparison is retrospective. Its bounds are conditional on the values actually recorded at the selected inputs. No experiments or new molecular dynamics are required to repeat the calculation.

| Evaluation | Points | RMS (K) | Worst (K) | Absolute error <10 K |
|---|---:|---:|---:|---:|
| Seven withheld, variable heat, both events and input labels | 7 | 2.60 | 4.50 | 7 |
| Seven withheld, fixed heat and final melting alone | 7 | 2.53 | 3.55 | 7 |
| Same series, one withheld at a time | 14 | 3.21 | 5.81 | 14 |
| Transfer from the selected seven to historical markers | 21 | 10.26 | 27.54 | 15 |
| Study 38 on the separate historical panel | 391 | 15.16 | 60.31 | 245 |
| Project Sangster–Pelton on the same panel | 391 | 18.26 | 97.94 | 256 |

With variable heat and shared transfers the selected seven final readings alone lose the 10 K guarantee. Adding the earlier events and primary labels at those seven feeds gives a largest allowance of 8.55 K. The minimum count was established for fixed heat alone.

Only three of the seven fixed-heat midpoint estimates fall within the stated ±2 K width. Both pure standards miss that width. The 391-record benchmark mixes event types. No compact equation met the pointwise target across the project. The many numerical variables used to certify existence and exclusion are outside the compact equation competition. These calculations do not establish operating limits for nuclear or other equipment.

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

Run `make thermodynamics` to reconstruct the Gibbs energies from saved curvatures, check phase stability and heat balances, and compare the [two stable liquidus curves](results/midpoint_liquids.csv) with the seven midpoint estimates in each case. The [thermodynamic review](docs/THERMODYNAMICS.md) explains the checks and their limits.

Run `python tools/verify_slope.py` with standard Python 3.13 to check all twenty equal-enthalpy pairs directly from the saved curves. Use `python tools/phase.py` in the installed environment to regenerate them.

The last Make command regenerates the activity bounds, shared calorimetry, screening calculations, two-event examples and the paper. For a shorter check of the original 84 saved examples use `python tools/revision.py --verify-only`. The first example chooses another sufficient design. The next two commands require new directories, each outside the checkout. The audit rechecks historical evidence. The full final-series replay omits all saved final-series results before recomputing them. Install a C++17 compiler for the latter, plus TeX Live and Poppler for the article. See the [guide](docs/RELEASE.md) for the distinctions between archived evidence, tests, simulations of possible liquids and fresh predictions.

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
