# Coordination and entropy in LiF–KF

Read [coordination.pdf](coordination.pdf) for the theory and comparison and [matched.pdf](matched.pdf) for the earlier calibration. See [matched_readme.md](matched_readme.md) and [sources.md](sources.md) for data provenance and versions. No molecular simulations or network requests are needed.

From the unpacked root run the following with Python assertions enabled. Keep the three reference modules in the parent directory.

~~~bash
cd ordering
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python coordination.py
python coordination_plot.py
python coordination_probe.py
pdflatex -halt-on-error coordination.tex
pdflatex -halt-on-error coordination.tex
~~~

## Assumptions and interpretation

- [Igarashi et al., Table 3](https://www.jstage.jst.go.jp/article/nikkashi1972/1985/10/1985_10_1821/_pdf#page=5) gives fitted coordination parameters for molten 1:1 LiF–KF at 545 °C. Li–F was fixed during the final refinement. Shell degree ranges are illustrative. The local linear programs in shell_bounds.csv allow arbitrary probabilities for integer counts subject to the two observed means. The random column pair assumes independent labels with a common Li contact probability. An effective multiplicity m is only assigned at equimolar composition. As before, 4 x_LiF x_KF scales the thermal contribution away from that point. No shell population vs composition has been inferred.
- In coordination_scores.csv, Li, mixed, F and two stand for m = 0.5, 0.800708, 1 and 2. They denote trial counts. A one-mode-per-F interpretation does not establish a physical species. Pooled and direct use the same two-parameter free energy but different low-temperature inputs. Each minimizes scaled squared differences with seven starting guesses. The direct target is the weighted slope of the nine means. The pooled target uses an approximate interval. See matched_readme.md for scales and uncertainty limitations. The optimizer floor on the positive field h is 0.001 K. Near that floor the sharp crossover prediction is unreliable.
- Closed solves the hot interval and zero residual excess entropy using up to six starting points with h between 0.001 and 6000 K and J between 0 and 2500 K. Closed_root additionally uses the pooled mean to infer m in the bracket 3 to 16. Mild minimizes J/h within one working scale of both pooled and hot targets from five starts. This illustrative criterion favors broader curves. The calculations do not prove global optimality. Numerical solution is distinct from microscopic validation.
- Each main case has checks for the two reference conditions, the enthalpy and heat-capacity derivatives, ternary anchoring, liquid convexity over the composition triangle at 732.9–1100 K, sampled solid driving forces and monotonic binary liquidus branches. Cooperative cases also check the entropy identity and pointwise ceiling. The m profile and sensitivity grid support interpretation and do not repeat the full phase checks.
- Temperatures are K. Hfus, H1121 and Gex use J/mol. Heat capacity and entropy use J/mol/K. The deficit columns are positive losses mRI(z) at the binary reference and diffraction temperatures. The pooled and direct scaled errors use different denominators. Difference is the 800–850 K mean minus the 1025–1075 K mean. Peak and grid_peak use a 1 K grid in 775–1360 K. Step_at_J is CpE(J−1 K) minus CpE(J+1 K) when that interval is in range. ANL_K uses the mean batch assay. DB refers to calculated database values. Binary liquidus and enthalpy RMS and maximum absolute differences use ten and nine observations respectively. The H1121_within count uses the original reported error scales.
- coordination_profile.csv spans 61 multiplicities with three calibration rules. coordination_sensitivity.csv spans three multiplicities, three hot targets and three assumed background entropies. A nan in sensitivity results denotes no unique match located by the bounded searches. These scenarios do not define a confidence interval.
- coordination_probe.csv contains equimolar activity predictions under pure liquid standard states. The geometric mean of the two salt activity coefficients equals exp(Gex/RT). Distinguishing two fixed predictions by disjoint equal uncertainty intervals requires half-width less than half their separation. Model uncertainty is excluded. This table contains no measured activities.
