# Evidence guide and calculation record

## 16   Where to check the earlier work

The report synthesizes archived decisions and selected numerical tables. It does not claim a new audit of every historical file. The workspace links below point to working records. In the standalone PDF use the section and folder names to locate the same records.

### Mathematical and aqueous foundations

- [Binary stability ceilings](../n1_bounds/THEOREM.md), [curvature framework](../a1_unification/UNIFICATION.md), [ternary stability and limits](../ternary/RESULTS.md), [closed-loop association](../c1_closed_loop/C1_RESULTS.md) and [counterexample to the touch-count conjecture](../touch_count/RESULT.md). Some results are explicitly conjectural or numerical. Check the assumptions separately.
- [Aqueous model inventory](../electrolytes/model_platform_review/study_inventory.csv), [family rankings](../electrolytes/model_platform_review/REPORT.txt), [six-salt closeout](../electrolytes/failure_synthesis/closeout_2026_10_22/REPORT.pdf) and [aggregate comparison](../electrolytes/failure_synthesis/closeout_2026_10_22/aggregate_table.tex). The aqueous metric averages per-salt RMS values. The molten-salt system metric instead averages mean squares and takes the root.
- [Polymer benchmark](../polyzwitterion/benchmark_v5/REPORT_benchmark.md), [hydration and stability](../polyzwitterion/MODEL_OPTIONS.md), [prepared-state audit](../polyzwitterion/initial_state_information_audit/audit.json) and [salt coupling](../polyzwitterion/salt_response_coupling_audit/audit.json).
- [Project A protocol](../project_a.md) and [subsequent Stage 1 decision](../project-a-electrolytes/reports/FINAL_DECISION.md). The final report supersedes the earlier statement that the pilot had yet to run. [LLM-assisted thermodynamics presentation](../presentations/llm_thermodynamics_30min/llm_thermodynamics.pdf) covers the research workflow.

### Molten-salt development

- [Mathematical identifiability](../mathematical-thermodynamics/identifiability.pdf), [FLiNaK sensitivity](../mathematical-thermodynamics/flinak_results.pdf), [fusion heat](../mathematical-thermodynamics/heat_results.pdf) and [thermal pairs](../mathematical-thermodynamics/thermal_pairs.pdf).
- [Matched ordering](../mathematical-thermodynamics/ordering/matched.pdf), [coordination](../mathematical-thermodynamics/ordering/coordination.pdf), [vibrational entropy](../mathematical-thermodynamics/ordering/entropy.pdf), [framework](../mathematical-thermodynamics/framework/README.md), [connectivity](../mathematical-thermodynamics/connectivity/README.md), [microscopic response](../mathematical-thermodynamics/microscopic/README.md), [calorimetry](../mathematical-thermodynamics/consistency/report.pdf), [field comparison](../mathematical-thermodynamics/coordination_response/README.md) and [consistency bounds](../mathematical-thermodynamics/consistency_limits/README.md).
- [28 · Electronic response](../mathematical-thermodynamics/entropy_transfer/README.md), [29 · Networks](../mathematical-thermodynamics/statistical_network/README.md), [30 · Competition](../mathematical-thermodynamics/fluoride_competition/README.md), [31 · Melting events](../mathematical-thermodynamics/melting_events/README.md), [32 · Distinct ternary terms](../mathematical-thermodynamics/symbolic_faces/README.md), [33 · Four layers](../mathematical-thermodynamics/symbolic_grammar/README.md), [34 · Hierarchy](../mathematical-thermodynamics/hierarchical_response/README.md) and [35 · Ion features](../mathematical-thermodynamics/cation_ladder/README.md).
- [36 · Overlap](../mathematical-thermodynamics/overlap36/README.md), [common comparison](../mathematical-thermodynamics/overlap36/results/grades_groups.csv), [37 · Selective exchange](../mathematical-thermodynamics/liquidus37/README.md), [38 · Tree](../mathematical-thermodynamics/exchange38/README.md), [solid exclusion](../mathematical-thermodynamics/exchange38/solid_bound.md), [39 · Freezing intervals](../mathematical-thermodynamics/solids39/README.md) and [solid sensitivity](../mathematical-thermodynamics/solids39/results/combined.csv).

### External sources for the next round

[ORNL-2548, §§3.9–3.11](https://digital.library.unt.edu/ark%3A/67531/metadc1016322/m2/1/high_res_d/4234144.pdf#page=32) labels the Rb-bearing diagrams preliminary. [Yin et al., Table 5](https://doi.org/10.1016/j.jfluchem.2018.09.008) gives a different predicted transition. Both need to remain separate in the provenance table. [Dixon et al.](https://doi.org/10.1016/j.molliq.2024.125056) supplies historical sections and thermal data. The [FLiNaK interlaboratory report, Fig. 7](https://www.osti.gov/servlets/purl/2998825#page=27) illustrates method-dependent Cp trends. [ORNL’s database description](https://mstdb.ornl.gov/about/) identifies the assessed models and provenance material to check before comparing. No new database assessment was run here.

## 17   Reconstructing the new comparisons

The current work uses the workspace under mathematical-thermodynamics. Archive versions and assumptions remain unchanged. The outputs in research-plan are ordinary CSV tables. For the Study 39 system RMS and all-pass count, replace the 13 affected errors with the collective rows of [transfer.csv](../mathematical-thermodynamics/solids39/results/transfer.csv) and regroup by chemistry. The original liquid functions and equilibrium solver are available in the [Study 39 package](../mathematical-thermodynamics/solids39.zip).

### records.csv · one row per nominal comparison

Join [Study 39 floor](../mathematical-thermodynamics/solids39/results/floor.csv) to [Study 37 ledger](../mathematical-thermodynamics/liquidus37/results/ledger.csv), filtered to SP, on integer ID. Check component identities, composition and observed T. Use DATA from the inherited model at full precision and the bridge liquid from Study 38. Apply the [states function](../mathematical-thermodynamics/solids39/equilibrium.py) at T ± 10 K and take the largest drive and its phase. Positive favors precipitation. For section 09 repeat the ID 523 upper-edge test with W set to collective. Both signs agreed with the archived temperature test on 391/391 rows.

Assign four disjoint classes. Pass if |error| < 10 K. For remaining points, the pure floor class has pure-only crossing at least 10 K above T. High other consists of remaining high predictions. Low is at least 10 K low. No measurement uncertainties were inferred. The categories can change if event identity or reference functions change.

### comparisons.csv · 48 overlapping summaries

Cation codes L, N, K, R and C denote Li, Na, K, Rb and Cs. The halide follows the dash. Each row gives n, point RMS, peak absolute error, strict pass counts for both models, passes unique to either and the fraction of the original Study 38 squared error. There is one overall row, 34 systems, three cation counts, six count-by-halide groups and four error classes. Only disjoint groups may be added. Equal-system RMS uses the square root of the unweighted mean of squared system RMS values.

### diagnosis.csv · 19 parent and three challenger cases

Use [Study 39 events](../mathematical-thermodynamics/solids39/results/events.csv). For each ID, call onset and highT with the recorded feed. Recompute the three affected ternary feeds with the collective W alternative. Keep all other inputs fixed. At the solidus, evaluate both liquid potential vectors, then evaluate each coexisting solid at fixed and reoptimized composition and all other candidates as specified in section 06.

Checks performed include agreement of original endpoints with the saved values to 0.00001 K, the weighted fixed-drive identity and nonnegative terms within 0.00001 J/mol. Values near zero include floating-point roundoff. The separation into terms is an analytical accounting exercise. It depends on the selected solid assemblage and representation. At a degenerate coexistence compare all admissible decompositions before interpreting term rankings.

### witness.csv · a scalar exclusion

Use feed 523 and the exact y of section 10. Multiply the vector of pure precipitation drives by y and subtract RT Σ yᵢ ln yᵢ + 2500 z, where z = yK yRb. For the collective variant also subtract 16 R ln(1.5) (T−1098 K) z². Solve each zero between 723.15 and 850 K. For a = −2, 0, 1, 2 and 8 independently maximize the K–Rb drive and check that it bounds the fixed trial from above. The analytic cancellation establishes the all-a claim.

## 18   How the independent reviews changed the plan

The two AI reviewers worked separately from the same project archive. Their agreement provides two derivations. They share standard states, records and numerical infrastructure. Independent measurements and outside peer review remain necessary.

| Proposal | Decision and evidence |
|---|---|
| Phase reviewer · test solid products and separate ideal geometry | Adopt. The three-solid product set at 523 fails a composition and chemical-potential check. At unchanged geometry ideal mixing alone selects 13 of 19 fixed winners. |
| Both · test the two liquid terms together | Retire under the stated assumptions. Exact rational cancellation works with either two or three trial solids. A different result after changing the binary parent requires a new calculation. |
| Molecular reviewer · distinguish entropy from thermal response | Adopt. Use the test that imposes a lower endpoint only at A. It needs fewer assumptions about B than the phase reviewer's four-endpoint test. Keep both derivations for comparison. |
| Molecular reviewer · test one finite-shell asymmetry | Tested and rejected as a universal replacement. Study 30 already used finite populations. The present test isolates a change to the coherent energy embedded in Study 38. |
| Both · revisit binary references before adding mechanisms | Adopt conditionally. Preserve provenance and consistency. A literature model used for development cannot count as unseen validation. |

### Reproduce the follow-up calculations

Run the scripts in the research-plan directory with Python and the archived dependencies. The [package notes](README.md) describe the standalone layout. See also the [phase report](reviews/phase-equilibrium.md) and [molecular report](reviews/molecular-models.md).

- [review_checks.py](review_checks.py) verifies the cancellations with rational fractions and independently projects the archived liquid potentials. [Bounds](review_checks.csv) gives energies in J/mol, roots in K and required entropy in J/mol/K. Unsuffixed lower tests use the all-solid support at B only, while columns containing 523 use A only. The last two columns sample the reaction constraint at 0.1 K intervals. The phase review gives the analytic argument. [Control](control.csv) tests the cubic upper roots.
- [shell_screen.py](shell_screen.py) computes [individual residuals](shell_screen.csv) and [group scores](shell_summary.csv). The column dH_Jmol gives the change at the feed. It also equals the energy correction. A lower temperature at the same composition may help or hurt depending on the original sign.
- [geometry_control.py](geometry_control.py) writes [projections](geometry.csv) for every active solid. Compare full and ideal winners before interpreting excess contributions. The code uses the archived solver’s selected assemblage at degeneracy.

### Source status

The [NIST catalog](https://doi.org/10.6028/NBS.NSRDS.61p1) identifies the Janz compilation as eutectic data. The local label “other” is a project grouping. It does not establish what the original observer saw. Check the primary record and shared data lineage before choosing a reaction. The archived pre-review program remains available separately.
