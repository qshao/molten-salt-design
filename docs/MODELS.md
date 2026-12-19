# Research record by physical question

This index spans the molten-salt program, including attempts that failed, diagnostic constructions, tests of input data and the retained controls. A study can evaluate several related formulas. A temperature prediction, a proof of compatibility, and a sensitivity test answer different questions. Original reports and data are preserved alongside the code. Each linked study is relative to this release.

## How to find a result

* [Table directory](tables.csv) indexes all 1,973 CSV and compressed CSV files, including inputs, data checks and the early identifiability example. Column names and record counts are retained. Files with unusual layouts should be read with their original script.
* [Labels by table](models.csv) maps categorical fields such as model, method, law, rule and variant to the original file, occurrence count and first and last data records. Indices start at 1 after the header. Labels can recur noncontiguously. The index includes data collection methods and controls. Some experiments identify an equation only by file or section.
* [Temperature score rows](model_scores.csv) collects 2,611 rows with the common 391-record, 34-system score schema, including repeated baselines, variants, subsets of affected equations rescored on the whole panel, held selectors and arithmetic diagnostics. Rows retain the original panel and provenance. They are not 2,611 independent models. To interpret a row read its local review, phase assumptions, budget and withholding scheme. Earlier metrics with different units remain in their own tables.
* [Input and comparison definitions](../history/research-plan/EVIDENCE.md), [historical panel](../history/research-plan/records.csv), [sources](../history/mathematical-thermodynamics/overlap36/sources.md), [twelve-cycle protocol](../history/research-cycles/PROTOCOL.md) and [final research log](../history/research-cycles/frontiers/LOG.md) define the data lineage.

Use the task in the left column with the isolated runner. For example, from the root use `python tools/replay.py exchange38 ../exchange38-run`. Every call requires its own new output directory. Open the linked folder for original code, theory, output files and data reductions. Older links to previous workspace ZIPs or unrelated aqueous and polymer lines are historical context. The accompanying snapshots replace those ZIP instructions for this release.

## From Gibbs derivatives to discrete mechanisms

| Replay task and source | Question and result |
|---|---|
| [thermal](../history/mathematical-thermodynamics/) | An [identifiability example](../history/mathematical-thermodynamics/identifiability.pdf) exhibits a perturbation invisible to the recorded observations. [FLiNaK](../history/mathematical-thermodynamics/flinak_results.pdf), [heat](../history/mathematical-thermodynamics/heat_results.pdf) and [thermal pairs](../history/mathematical-thermodynamics/thermal_pairs.pdf) separate coexistence constraints from enthalpy and heat capacity. A measured eutectic alone leaves thermal freedom. |
| [ordering](../history/mathematical-thermodynamics/ordering/) | Joint and matched-composition LiF–KF references, cooperativity, coordination, vibration and activity. Varying the reference changes inferred thermal corrections. The matched and unmatched calculations have different calibration bases. |
| [framework](../history/mathematical-thermodynamics/framework/) | Compared sharing a Gibbs architecture with sharing numerical values. Retained shared identities and distinct system information. |
| [connectivity](../history/mathematical-thermodynamics/connectivity/) | Local network and loop changes can alter thermal response while preserving a mean constraint. Connectivity remains underdetermined. |
| [microscopic](../history/mathematical-thermodynamics/microscopic/) | Local fields, two-state response, spectral constraints, induction, rotor and association hypotheses. Imposed coexistence is calibration. Multi-property agreement remained limiting. |
| [consistency](../history/mathematical-thermodynamics/consistency/) | Compared 14 thermal descriptions. Calorimetry and reference differences leave several explanations viable. |
| [coordination_response](../history/mathematical-thermodynamics/coordination_response/) | Coordination and mixed-field response tested recurring scaled errors. A lower central residual could coexist with a larger worst error. |
| [consistency_limits](../history/mathematical-thermodynamics/consistency_limits/) | Fixed, anchored, additive and trace responses. Trace passed 306 of 441 thermal scenarios under this study's criteria. These counts describe scenarios, not independent experiments. |
| [entropy_transfer](../history/mathematical-thermodynamics/entropy_transfer/) | Study 28 examined electronic response, entropy and symbolic selection. Six inherited groups passed 332/441. Kept the ten-coefficient trace control. |
| [statistical_network](../history/mathematical-thermodynamics/statistical_network/) | Study 29 added statistical networks and strain. The search did not improve both RMS and tail sufficiently. |
| [fluoride_competition](../history/mathematical-thermodynamics/fluoride_competition/) | Study 30 shared an electronic fluoride response. A 658.4 K ternary eutectic came with 0.797 Pa at the 900 K pressure test and worse upper-curve errors. |
| [melting_events](../history/mathematical-thermodynamics/melting_events/) | Study 31 distinguished melting events from overall composition and carried a three-contact charge mechanism into subsequent searches. |
| [symbolic_faces](../history/mathematical-thermodynamics/symbolic_faces/) | Study 32 selected terms by ternary face. Reduced worst held error came with a worse RMS. |
| [symbolic_grammar](../history/mathematical-thermodynamics/symbolic_grammar/) | Study 33 composed four layers of mechanisms. Retained the trace reference after transfer tests. |
| [hierarchical_response](../history/mathematical-thermodynamics/hierarchical_response/) | Study 34 investigated shared hierarchy and response of binary edges. Post hoc binary changes require separate validation. |
| [cation_ladder](../history/mathematical-thermodynamics/cation_ladder/) | Study 35 varied cation count and halide. The favorable omitted-pair comparison failed to establish transfer across halides. |
| [overlap36](../history/mathematical-thermodynamics/overlap36/) | Study 36 aligned inputs and event labels for the 391 observations in 34 systems. Use the source ledger to identify reused markers. |
| [liquidus37](../history/mathematical-thermodynamics/liquidus37/) | Study 37 resolved phase selection and selective exchange on the V12 base for LiF–KF–CsF. The local improvement motivated further tests across chemistries. |
| [exchange38](../history/mathematical-thermodynamics/exchange38/) | Study 38 assigned mechanisms by ion features. [Predictive reference](../history/mathematical-thermodynamics/exchange38/results/predictions.csv) at 15.16 K RMS and 60.31 K maximum. SP has higher point coverage. |
| [solids39](../history/mathematical-thermodynamics/solids39/) | Study 39 examined solid solutions and correlated contacts. Solid-phase changes can shift the liquidus and lose other constraints. Kept the original liquidus control. |

## Twelve cycles with the fixed panel

[Planning evidence](../history/research-plan/) and [budget checks](../history/research-cycles/next-models/) use task `planning`. The common references are Study 38 and project SP. Values below are RMS / largest absolute error in K when the full panel applies. Only a temperature error strictly below 10 K counts as a pass. Historical diagnostics can exceed the budget.

| Task | Review and findings |
|---|---|
| cycle1 | [Provenance and support](../history/research-cycles/cycle1/REVIEW.md). Audited event meaning, missing crystals, phase identity and derivative bounds. A liquid adjustment cannot repair every solid conflict. |
| cycle2 | [Edge substitution](../history/research-cycles/cycle2/REVIEW.md). LiCl–CsCl substitution gives 14.45 / 60.31 and NaF–KF gives 15.01 / 59.62. Edge changes also alter multicomponent phase predictions. |
| cycle3 | [Conservation and directional terms](../history/research-cycles/cycle3/REVIEW.md). Conserved populations with a repeat term give 15.24 / 68.27. [Record review](../history/research-cycles/cycle3/DING.md) documents the disputed chloride marker. |
| cycles4-6 | [4](../history/research-cycles/cycle4/REVIEW.md) directional entropy 18.59 / 92.50. [5](../history/research-cycles/cycle5/REVIEW.md) saturating induction 19.28 / 95.29. [6](../history/research-cycles/cycle6/REVIEW.md) compact selector 16.67 / 60.56. The lower peak outside the budget did not qualify. |
| cycles7-9 | [7](../history/research-cycles/cycle7/REVIEW.md) local curvature helped selected contacts. [8](../history/research-cycles/cycle8/REVIEW.md) conserved edges constrain association. [9](../history/research-cycles/cycle9/REVIEW.md) 27-choice diagnostic 14.49 / 50.15, sensitive to withheld records. |
| cycles10-12 | [10](../history/research-cycles/cycle10/REVIEW.md) tested composition against thermal inequalities. [11](../history/research-cycles/cycle11/REVIEW.md) molecular moments 17.91 / 108.98. [12](../history/research-cycles/cycle12/REVIEW.md) square loops 18.06 / 108.52, with instability in a separate variant. |

The [first](../history/research-cycles/REPORT.md), [second](../history/research-cycles/CYCLES46.md), [third](../history/research-cycles/CYCLES79.md) and [fourth](../history/research-cycles/CYCLES1012.md) reviews explain the decision after each block. [Publication assessment](../history/research-cycles/publication-review/) records the limitations known at that stage.

## Additional challenges and the paper

| Replay task | Outcome and evidence |
|---|---|
| [collective](../history/research-cycles/collective/) | Added calorimetric, volumetric and activity constraints. The data available for the disputed fluoride feeds remained insufficient for independent validation. |
| [feasibility](../history/research-cycles/feasibility/) | An unrestricted stable Gibbs construction can meet all 20 nominal NaF–KF–CsF temperatures. Excess flexibility and unsampled behavior limit interpretation. |
| [validation](../history/research-cycles/validation/) | LiF–KF–CsF 28/28 at the construction points. Leaving out an entire section gives 1/12 or 4/15. Five-section comparison with the digitized Dixon assessment gives no clear overall winner. |
| [frontiers-theory](../history/research-cycles/frontiers/theory/SIMPLEX.md) | Conditional bounds on curvature and phase geometry depend strongly on the assumed invariant. |
| [frontiers-physics](../history/research-cycles/frontiers/physics/ASSOCIATES.md) | Ideal independent clusters can require implausible sizes. [Mixed sizes](../history/research-cycles/frontiers/physics/MIXED.md) and [scarce species](../history/research-cycles/frontiers/physics/SCARCE.md) test alternative explanations. |
| [frontiers-transfer](../history/research-cycles/frontiers/transfer/BRIDGE.md) | Repeated-ion exchange, selection and transfer checks retained the Study 38 reference. |
| [frontiers-binary](../history/research-cycles/frontiers/binary/) | Binary links, contacts, thermal constraints and propagation into mixtures. Local improvements did not satisfy the full comparison. |
| [frontiers-solids](../history/research-cycles/frontiers/solids/) | Alternative terminal crystals, composition uncertainty and common thermal paths change the conditions for exclusion. |
| [frontiers-forecast](../history/research-cycles/frontiers/forecast/) | [Moments](../history/research-cycles/frontiers/forecast/MOMENTS.md), [invariant](../history/research-cycles/frontiers/forecast/BASIN.md), [heat compatibility](../history/research-cycles/frontiers/forecast/DROP.md) and [neutral activity differences](../history/research-cycles/frontiers/forecast/DESIGN.md). Mixed support across sources. |
| [frontiers-extra](../history/research-cycles/frontiers/forecast/EVERY.md) | Counterexamples exclude all smaller fixed sets. Exactly six of 3,432 seven-feed sets suffice under the main assumptions. Assay uncertainty can increase the count. |
| [frontiers-final](../history/research-cycles/frontiers/results/forecast/) | Matched controls, transfer, simultaneous liquid and heat sensitivity. Compare [same-source](../history/research-cycles/frontiers/results/forecast/control_scores.csv) and [historical scores](../history/research-cycles/frontiers/results/forecast/across_scores.csv). |

Use `frontiers-all` for an ordered replay without any saved frontiers result files. The [three](../history/research-cycles/frontiers/REVIEW1.md) [research](../history/research-cycles/frontiers/REVIEW2.md) [reviews](../history/research-cycles/frontiers/REVIEW3.md) document how the question narrowed. The final manuscript concerns the binary design problem. The available evidence does not establish a general-purpose process model.
