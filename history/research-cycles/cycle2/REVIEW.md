# Cycle 2 review | Why a better binary can give a worse mixture

03:19–05:19 UTC on 18 December 2026. [Original plan](PLAN.md) · [Criteria](../PROTOCOL.md) · [Two diagnostic plots](results/comparison.pdf) · [Reproduction](REPRODUCE.md)

**Retain Study 38 as the working comparison. No candidate passes.** A subset of the assessed binary functions reduces average error. Almost all of the worst error remains. A molecular correction that resolves the identical-species limit makes the Rb-rich predictions worse.

| Comparison | Point RMS K | Equal-system RMS K | Peak K | Below 10 K /391 | Full systems /34 | Above 40 K | Within widths /15 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Study 38 |15.16|17.97|60.31|245|8|10|1|
| SP |18.26|29.22|97.94|256|6|20|1|
| Exchange LiCl–CsCl only |14.45|17.53|60.31|258|8|9|1|
| Exchange NaF–KF only |15.01|17.87|59.62|246|8|10|2|
| Thermal shell, 12 contacts, assignment |16.13|22.66|85.47|237|8|10|1|

[All comparisons](MOLECULAR.md) include per-observation errors, changes to phase and derivative signs, three worst chemistries, width exceedances, grouped exclusions and caloric checks. The SP substitutions are diagnostic controls. They use external assessed equations. The NaF–KF exchange adds two incorrect slope signs and two within-branch turns. A better LiF–RbF binary produces worse descendant RMS. All 34 system and five cation exclusions retain the reference over the new molecular candidates. On the separate 29-entry numerical panel the reference has 19.37 K RMS, 53.37 K peak, 16 strict passes and 2/11 within stated widths. S5 and the 78.6% RbCl feed fail on both heating and cooling.

## Changes to our understanding

1. [Early Oak Ridge evidence](ARCHIVE.md) changes how confidently to interpret IDs 523 and 524. The first presentation calls them minima. The later report calls them preliminary eutectics. The early and later LiF–RbF diagrams reverse the ranking of Study 38 and SP. Mixing selected readings across versions can force a >20 K failure. No point has been silently removed.
2. [Two simultaneous exact trough minima](TROUGHS.md) at 517 and 523 are incompatible under broad curvature bounds. [Allowing finite melting spans](THERMAL.md) quantifies the trade between curvature and enthalpy. The alternative collective solid substantially weakens that constraint. [KF insertion](INSERTION.md) at 524 requires strong stabilization in the dilute region and a sharp change toward the reported feed. Simply weakening the count of distinguishable K/Rb states moves the wrong way.
3. [Original condensate and thermocouple files](VAPOR.md) expose uncertainty beyond the printed width. The ratio between Cs and K signals challenges the model. Alternative gas speciation, sample composition and temperature readings prevent attribution to a particular liquid correction.
4. [Bounds on extra cluster populations](SHELLS.md) reject a large positive-count family at IDs 15 and 751. Even independent populations on up to 24 sites fail with weight cap 6, divisor 6 and the stated 10 kJ/mol van ’t Hoff bound at nominal feeds. The 12-site result for Study 38 survives a four-pixel reading sensitivity. The 24-site result is more fragile.
5. [A new convex ensemble test](ENSEMBLES.md) explains why averaging the explored mechanisms cannot reach the target under the common phase interpretation. Even without limiting the number of mixture weights, fixed composition-independent weights fail at least 73 original and nine numerical points. With composition-dependent weights the value of the Gibbs energy alone still excludes twelve original points. No such value exclusion has yet been found on the numerical panel. This distinction motivates an additional stability test.

## Decision for cycle 3

Follow the [next plan](../cycle3/PLAN.md). First check the S5 event and assess the ability of a stable liquid to reach the required chemical potentials. Test a mechanism that can move Gibbs energy outside the current library. Keep explicit contact conservation and the thermal response central. No new simulation or continuous liquid parameter fitting is justified.
