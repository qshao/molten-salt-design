# Can exact conservation of local populations fix the tail?

**Decision.** Keep Study 38. Constraining the weighted populations repairs a microscopic inconsistency in one interpretation of the overlap term. It fails the temperature and transfer criteria. The reference itself does not require those populations to represent the bulk composition if it describes the statistics of a biased subset of local sites.

[Design and equations](HYPOTHESIS.md) · [Implementation](conserved42.py) · [All scores](results/balance_scores.csv) · [Numerical panel](results/balance_numerical.csv) · [Grouped selection](results/balance_groups.csv)

| Neighborhood with repeat retained | Point RMS K | Equal-system RMS K | Maximum K | Strict passes /391 | Complete systems /34 | Widths /15 |
|---|---:|---:|---:|---:|---:|---:|
| Independent Poisson, mean 12 (reference) |15.162|17.969|60.315|245|8|1|
| Conserved Poisson, mean 12 |15.243|18.721|68.274|246|9|1|
| Independent fixed 12 |15.157|18.001|60.355|245|8|1|
| Conserved fixed 12 |15.245|18.818|68.321|246|9|1|
| Independent fixed 6 |15.563|20.457|79.856|241|9|1|
| Conserved fixed 6 |15.641|21.003|81.073|239|7|2|

Dropping the repeat term loses the LiF–KF–CsF eutectic and peritectic sequence in [all six cases](results/balance_sequence.csv). All six retain it with the repeat term. Conserved Poisson and the original both match 43/45 resolved slopes and 2/3 bends, with two [turns inside branches](results/balance_shape_counts.csv). On the 29 numerical records, conserved Poisson changes the RMS from 19.374 to 19.363 K and peak from 53.365 to 53.351 K. Both give 16 strict passes, two complete systems and 2/11 inside published widths. Conserved six-site counts raise that to 3/11 at the cost of the 81 K ledger peak. The panels include related measurements and are reported separately.

## Mechanism of failure

For fixed n the partition sums multinomial counts over a finite shell. For random n the independent count variables are Poisson distributed. The bias rewards simultaneous occupancy by the required kinds of cation. Its derivatives with respect to the logarithms of reference intensities are changes in expected counts. Eliminating the intensities by matching the weighted means to nx is a convex dual problem in log activities. The Hessian of the log partition is a count covariance. Fixed n needs one gauge removed. The liquid Hessian uses the inverse covariance on the independent coordinates and subtracts the unweighted counterpart. The resulting change is entropic for constant weights. It cannot supply an independent mixing heat or heat capacity.

[Occupancies and chemical potentials](results/population.csv) and [full phase calculations](results/balance_temperatures.csv) give a sign test. Consider the conserved versus independent Poisson comparison. Values of the weighted means below are divided by 12. In the unconstrained problem the sum need not be one.

| Observation | Feed Na/K/Rb | Unconstrained mean K | Change in G, J/mol | Change in μNa / μK / μRb, J/mol | Change in maximum solid drive at observed T, J/mol | Signed temperature error, K |
|---|---|---:|---:|---|---:|---|
| 521, chlorides | .45/.11/.44 |.1377|+62.5|+214 / −1163 / +214|+190|−11.22 → −4.99|
| 524, fluorides | .21/.05/.74 |.0809|+160.7|+369 / −1537 / +216|+183|+60.12 → +68.27|

In each case the correction makes K strongly prefer the liquid. The controlling solid contains only about 2% K, so the increase of the host chemical potential dominates. The chloride has a Na-rich Na/K solid. The fluoride has a Rb-rich K/Rb solid. The original chloride drive is −341 J/mol and the fluoride drive is +1448 J/mol. A positive correction helps only the former. Altering the dilute K statistics without stabilizing the majority Rb environment cannot resolve the fluoride discrepancy by this route. The phase identity at the historical minimum still needs experimental confirmation.

## Checks and withholding

- [384 derivative tests](results/balance_checks.csv) compare the projected Hessian, Euler and Gibbs–Duhem identities and the enthalpy and heat capacity derivatives. [15,600 state tests](results/balance_curvature.csv) cover 52 subsets of size two to five over both halides, including approaches to faces. These are sampled model checks. The five-cation states have no corresponding validation panel. The original binary limits and the free Poisson implementation agree within the tolerances in [the test script](checks42.py).
- With strict selection from the other systems, only the NaF–KF–RbF exclusion chooses a change. This makes the test maximum 68.274 K. The next two worst chemistries are NaF–KF–CsF at 60.315 K and LiCl–CsCl at 53.488 K. Withheld overall RMS is 15.250 K, equal-system RMS 18.806 K, ten errors exceed 40 K, 245 strict passes and eight complete systems remain. Source withholding also gives 68.274 K. All five cation exclusions keep the original. [Fold choices](results/balance_folds.csv) include a forced-choice diagnostic. These are retrospective comparisons of equations developed using knowledge of the difficult systems.
- Stop increasing the complexity of this particular count constraint. An independent test of the actual phase assemblage and of the majority-component activity near observation 524 would discriminate the missing physics more directly.
