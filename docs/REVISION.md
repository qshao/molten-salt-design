# Response to the two internal reviews

This first-round response describes commit `baa79b9`. The PDF links now open the latest revision. See the [second-round response](SECOND_REVIEW.md) for the current interpretation.

The two independent AI-assisted reports examined the draft at ca84bb8. The [revised article](../paper/manuscript.pdf) and [Supporting Information](../paper/supporting.pdf) examine which combinations of measurements permit a common Gibbs energy. Tables 2 and 3 bring together the new examples and the restrictions on heat and activity. The first and last melting events refer to the same samples. All references to 2 K for the first event describe a sensitivity calculation.

## Joint experimental test

**Referee 1, item 1 and Referee 2, item 1.** Table S2 now includes each earlier event from [Basin et al.](https://doi.org/10.1134/S003602360809026X). The within-sample difference at 40 mol% LiCl is 200 K. The 201 K difference uses the summary eutectic. That summary enters a separate sensitivity check and receives no extra weight.

A common invariant under the individual 2 K intervals must lie in 624.15–625.15 K. At the adopted standards and primary crystal identities, the lower bounds exceed 625.39 K for fixed heat at L = 24 and 625.30 K for printed calorimetry with two variable functions at L = 12. The discrepancy is small enough for rounding and event detection to matter. Other examples meet the reported summary with a 2 K allowance while missing individual events. The independent onset interval of 626.60–627.50 K remains disjoint.

Table 2 retains the original final-melting limit in every calculation. Changing the first-event half-width to 2.3 K or the entropy curvature limit to 30 permits a fixed-heat solution. Neither change has an independent calibration. Using the original 2 K limit for both events and the five transfer intervals with two common pure references gives the following [numerical examples](../results/examples.csv).

| Quantity | Lower KCl activity | Higher KCl activity |
|---|---:|---:|
| Invariant temperature, K | 625.150 | 625.083 |
| Final RMS / maximum, K | 1.645 / 2.000 | 1.676 / 2.000 |
| Earlier RMS / maximum, K | 0.707 / 2.000 | 0.704 / 1.933 |
| Mixing enthalpy at 58.2 mol% LiCl, kJ/mol | −2.633 | −3.676 |
| KCl activity there at 900 K | 0.19277 | 0.21774 |

The maxima round to the boundary. The largest unrounded deviation is 1.99999821 K. Small changes in the input assumptions can affect feasibility. The 1.04 kJ/mol difference is attained numerically. Its maximum remains unknown. These reconstructions use the observations they reproduce.

## Molecular interpretation and calorimetry

**Referee 1, item 2.** Figure 2 now gives partial chemical potentials and all fourteen final-temperature residuals. The two original examples differ from the pair in Table 2. At 58.2 mol% LiCl, between measured feeds, the last crystal is LiCl. Enthalpy and entropy changes leave only +0.81 J/mol in its chemical potential near 628.37 K. KCl differs by −489 J/mol at 900 K. The computed liquidus difference of 0.034 K is below experimental resolution. The text distinguishes the excess entropy of mixing from microscopic site populations and limits the statement about subideal chemical potentials to the examples shown.

**Referee 1, item 4 and Referee 2, item 2.** The article explains the solid-to-liquid reference conversion for the historical heat law. SI Section S5 gives the preparation differences, both readings of [Strzelecki et al.](https://doi.org/10.1063/5.0144910), temperature corrections, shared transfers and all eight heat-capacity observations. A 100 J/mol bound applies locally along the specified saturation paths. Extending it to the middle printed heat would require at least about 618 J/mol. The printed and prose alternatives have different consequences for the joint melting test.

The [cubic contrast](../results/heat_contrasts.csv) excludes every endpoint-zero cubic using literal derived widths. The exclusion disappears when the pure transfers enter once each as shared variables. A second contrast cancels both references. Its value of −10.12 ± 4.17 kJ/mol remains in tension with the specific historical law at −17.79 kJ/mol. Initial states, milling and composition remain potential sources of systematic error. The hard intervals carry no assigned joint probability.

## Measurements that could distinguish the liquids

**Both referees, item 3.** Figure 5 and Table S5 give bounds and numerical examples. SI Section S5 details the continuous inequalities and checks overlap by interpolation within each family. Under the final-melting constraints, fixed heat and shared references both allow a KCl activity of 0.22775 at 58.2 mol% LiCl and 900 K. A measurement there can leave the choice unresolved. LiCl at 40 mol% gives a larger signal for the original pair and has a stable liquid standard at 900 K.

The [exploratory calculation](../results/screen.csv) identifies KCl at 72.5 mol% LiCl and 1070.51 K as a candidate with two liquid references. At the original limits, the [outer bounds](../results/properties.csv) leave at least 535 J/mol between the two families using final melting. The error budget per side is below 267 J/mol, including uncertainty in temperature, assay, reference, junction and reaction. Allowing both variable limits to reach 24 admits a common activity of 0.136. This is a conditional proposal. A practical measurement would require a validated neutral-salt reaction and uncertainty budget.

**Open evidence.** The older Behl and Thulin numerical tables and their transport corrections could not be verified. SI Section S6 gives [calculated isotherms](../results/isotherms.csv) at the cited temperatures. A direct conversion of a [more recent electrode voltage](https://doi.org/10.1149/1945-7111/adee4a) fails and the electroactive complex cannot be equated to a neutral salt without further information. The activity row in Table 3 remains unscored.

## Predictive scope, crystals and external data

**Referee 1, item 5 and Referee 2, item 4.** The seven-measurement minimum concerns the finite historical table, final melting only, exact assays, fixed standards and heat law, pure crystals and L = 24. The calculation uses no omitted first-melting temperatures. Six seven-input sets suffice. The original 21.81 K separation is a constructed example. The paper distinguishes assay error, thermal lag and NaCl contamination. SI Sections S4–S5 report where the seven-input bound is lost. The [pure-standard sensitivity](../results/standards.csv) preserves fusion enthalpy and supplies additional primary labels. It does not repeat the full subset census.

Figure 4 marks the withheld point and states that both predictions miss its interval. [Reconstructing the liquids with mixed crystals](../results/crystals.csv) leaves opposing phase states at 830 K for both assumed solid interaction energies. The solid balances use the calculated minority fractions. The [four additional terminal measurements](../results/terminal.csv) give errors below 5 K for both Figure 2 liquids. They provide little information on the central compositions.

**Referee 2, item 5.** SI Section S6 retains the directly comparable methods and points to the archived Study 38 equations. The article places the bounds alongside [Bayesian model assessment](https://doi.org/10.1016/j.molliq.2025.127811). On the 21 historical points, the midpoint attains 10.26 K RMS and 27.54 K maximum with 15 errors strictly below 10 K. Shape-preserving interpolation attains 8.85 and 19.25 K. The pointwise transfer goal remains unmet.

**Open evidence.** We checked the scale and symbols of [Sangster and Pelton, Figure 12](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=13) and [recomputed the assessment](../results/historical.csv). The largest deviations occur at different markers, 163 and 164. All points remain. The authors’ stated 10 K agreement and the digitized markers remain unreconciled without the underlying numerical data.

## Reproduction and outstanding author actions

The [release guide](RELEASE.md) describes the 27 tests, independent reintegration of 84 saved numerical examples and reconstruction of the bounds. The [submission checklist](../paper/CHECKLIST.md) records the outstanding author declarations, external scientific review, reuse permissions, license and persistent archive identifier. No journal review or human endorsement is implied.
