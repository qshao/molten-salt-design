# Thermodynamic consistency of the phase calculations

## Five binary melts

The [article audit](../tools/check_article.py) evaluates the two chemical potentials independently from the SI functions. It computes partial molar excess Gibbs energies from tangent intercepts using complex-step differentiation. At fixed composition one salt must reach saturation while the other has a nonpositive driving force. At each eutectic both driving forces must vanish. The checks cover both entropy functions at 101 readings, five equimolar compositions and five eutectics. The two eutectic heats of fusion in each salt pair are checked against the same pure salt standards.

The [derivative checks](../tests/test_binaries.py) independently perturb the entropy asymmetry and repeat the saturation calculation. Equations (11) and (12) give local responses. Tables 4 and S23 report the finite shifts from separate equilibrium calculations. Their agreement in the limit tests the equations. It does not identify a microscopic mechanism.

## LiCl–KCl case study

The central conclusion survives an independent calculation. With the 40 mol% LiCl sample omitted, liquids A and B have the same mixing enthalpy curve, the same Gibbs energy of mixing and the same thermodynamic factor at the feed. Their different partial molar entropies put the feed on opposite sides of KCl saturation. At fixed temperature and pressure the equilibrium state minimizes the total Gibbs energy subject to both salt balances.

## What the 830 K calculation establishes

| Quantity at 40 mol% LiCl | A | B | Sangster and Pelton |
|---|---:|---:|---:|
| Liquidus, K | 827.608 | 832.403 | 830.270 |
| Difference from the omitted reading, K | +1.458 | +6.253 | +4.120 |
| Initial KCl chemical potential relative to solid, J/mol KCl | −64.829 | +64.829 | +6.981 |
| Initial LiCl chemical potential relative to solid, J/mol LiCl | −11373 | −11568 | −10479 |
| LiCl mole fraction in the equilibrium liquid | 0.400000 | 0.402684 | 0.400329 |
| Crystalline KCl, mol% of feed | 0 | 0.66654 | 0.08217 |
| Change in Gibbs energy, J/mol feed | 0 | −0.217034 | −0.002870 |

Only A agrees with the [Basin et al. liquidus](https://xylenepower.com/LiClKClEutectic.pdf#page=1) of 826.15 ± 2 K. The entire reported interval is below 830 K. All 97 constructed records using all fourteen final temperatures give a liquid feed. The upper limit of the original uncertainty interval is only 1.85 K below the test temperature. A maximum temperature error below 10 K would allow the wrong phase here. The reference uses [Sangster and Pelton, Eqs. 44 and 45](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=13) with the same pure fusion functions. It gives a eutectic at 0.59492 LiCl and 627.81 K and assigns KCl as the last crystal at 0.586, where Basin reports LiCl. Its fourteen-point RMS and maximum deviations are 10.61 and 19.90 K.

For A, the saturated liquid composition 0.397289 is hypothetical. Precipitating KCl would increase the LiCl fraction from 0.400 and move the liquid farther from saturation. For B, the initial driving force falls to zero after a small amount crystallizes. The integrated Gibbs energy decrease per mole of feed is consequently small.

## Independent calculation

Run `make thermodynamics` from the repository root after installing the [requirements](../requirements.txt). The [audit](../tools/audit_thermo.py) uses NumPy and SciPy and imports no saltbounds routines. It reads archived coefficients and temperatures, writes [results by liquid](../results/thermodynamics.csv) and [temperatures by withheld composition](../results/midpoint_liquids.csv), and stops on a failed check. Run `make revision` to repeat the searches before the checks. The calculations use floating point arithmetic. The separate bounds and verified inequalities in the article have their own verification procedures.

* **Scope.** The 180 records for pure crystals include 84 original examples, 6 paired examples, 40 equal-enthalpy records, 8 saturation records, 9 thermal records, 28 further examples from the matched comparisons, the two Figure 3 liquids, the two Figure S2 liquids and the reference. Some records repeat a liquid. The comparison covers 2,426 liquidus evaluations at retained compositions or reference points, including repeats. Earlier arrests constrain only the specified families. Six solid solution examples and two additional reconstructions of the midpoint predictions are checked separately.
* **Gibbs energy and activities.** Integrate each linear segment of the curvature twice and subtract the chord between the pure components. This recovers zero excess functions at both ends. Differentiate the molar function to obtain the two chemical potentials on a neutral formula-unit basis. The largest Euler residual was below 4 × 10⁻¹² J/mol. Centered composition differences gave a [Gibbs–Duhem](https://goldbook.iupac.org/terms/view/15329/html) residual below 5 × 10⁻¹⁰ for the weighted sum of the two log-activity derivatives. Six compositions and four temperatures were tested per liquid.
* **Temperature derivatives.** Complex differentiation of Δμᵢ/T recovered the dissolution enthalpy after multiplication by −T² to within 10⁻⁶ J/mol. A second temperature difference of the molar excess Gibbs energy recovered the excess heat capacity to within 10⁻⁶ J/(mol K). At the eutectic both saturation conditions hold and the positive heat of melting equals temperature times the entropy change. The total heat capacities are positive with the pure liquid functions in S5. A negative excess heat capacity is permitted. The pure solid capacities implied by the fusion functions are used in the two-phase integration. The separate room-temperature transfer corrections are approximate.
* **Phase stability and liquidus shape.** On each composition interval use the minimum ideal curvature and the smaller endpoint excess curvature. In the temperature correction, discard a nonnegative curvature contribution for nonnegative c. For negative c the expression is concave in inverse temperature, so its minimum is at an endpoint. Across 600–1100 K the lowest numerical lower bound on dimensionless liquid curvature was 3.116. The dissolution enthalpies are concave in temperature. At each end of the temperature range we checked all knots and all zeros of the mixing enthalpy curvature. Positive dissolution enthalpies and positive liquid curvature give a falling KCl arm and a rising LiCl arm. We also compared analytical slopes with differences of saturation temperatures at 0.400 and 0.725. A unique intersection follows from the end signs and monotonicity.
* **Phase amounts.** On the unmixed solid reference, minimize the Gibbs energy over the allowed amount of liquid and its composition, including the all-solid and all-liquid states. Compare with saturation, the [lever rule](https://www.doitpoms.ac.uk/tlplib/phase-diagrams/phasediags2.php/lever.php) and both salt balances. The equilibrium liquid mole fractions at the feed agreed within 10⁻⁷. Strict liquid convexity precludes a lower energy from splitting the liquid. In the six regular solid solution examples, check the solid Gibbs energy against the liquid tangent in both terminal regions, including the two contacts at each eutectic. The four omission calculations now also archive their [liquid curvatures](../results/crystal_curves.json).
* **Path independence.** Follow the LiCl liquidus from first melting to the disappearance of the last crystal. Integrate sensible heat of each phase and the partial molar dissolution heat of the additional LiCl. The first heat plus this integral agrees with the initial-to-final enthalpy change within 10⁻⁵ J/mol of feed in Tables S11 and S19. This includes the nonzero excess heat capacity case. Baseline choice still matters for comparison with a measured calorimetric peak.

## Can a single liquid reproduce the seven predictions?

Separate bounds at different compositions can use different Gibbs energy functions. For each of Tables S3 and S13, [construct one liquid](../tools/midpoint_liquids.py) with its liquidus within 0.099 K of each calculated midpoint, allowing numerical roundoff. The seven retained mixtures constrain the search. The additional inequalities use only the withheld compositions and previously calculated midpoint estimates. For the construction we choose the branch according to the side of 0.5824 and use the reported primary crystals at retained compositions. The audit independently checks each [saved function](../results/midpoint_curves.json), including the transfer and earlier arrest constraints for the shared case.

| Single liquid | Largest distance to a midpoint, K | RMS against seven withheld readings, K | Worst, K | Within ±2 K | Below 10 K |
|---|---:|---:|---:|---:|---:|
| Prescribed mixing enthalpy | 0.099 | 2.53 | 3.45 | 3/7 | 7/7 |
| Shared transfers and both events | 0.099 | 2.56 | 4.51 | 4/7 | 7/7 |

These are examples of approximate joint compatibility. The original midpoint scores remain unchanged. The construction is retrospective and the 0.10 K allowance was chosen after exploring feasibility. The data do not determine a unique function. Exact joint agreement with the midpoints remains unproved.

## Physical limits

Positive dissolution enthalpy throughout the hypothetical liquid continuation is an additional modeling assumption. Some extreme records approach 1 J/mol for LiCl at infinite dilution at 600 K. For A and B the minimum is 4.20 kJ/mol, and the KCl value at the feed and 830 K is 22.45 kJ/mol. The sign test alone allows weakly constrained extrapolations. Monotone liquidus branches also allow substantial variation of higher derivatives. The smoothness limit is empirical. The reconstructed functions are numerical examples and do not meet the original goal of a compact predictive equation with ten or fewer coefficients.

The model is isobaric. The checks do not determine pressure derivatives, absolute entropies, physical coordination species, nucleation rates or stability against an omitted crystal structure. A consistent melting enthalpy can still disagree with calorimetric data. See [Sections S7–S9](../paper/supporting.pdf) for those comparisons and the [article](../paper/manuscript.pdf) for scope. This review covers the article calculations, without extending the conclusions to all historical models or multicomponent salts.

## Reading the numerical record

In thermodynamics.csv, record numbers start at one in each source table. The two main liquids are saturation-1 and saturation-2. The columns gxx_bound and min_dh give the curvature bound and least dissolution enthalpy in J/mol for the indicated salt, mole fraction and temperature. The euler, gd, gh and cp columns give the largest identity residuals described above. The xe, te and latent columns give eutectic composition, temperature in K and heat in J/mol. At 830 K, mu and muLi are initial drives in J/mol of each salt, x_sat is KCl saturation composition, xl the actual equilibrium liquid composition, solid_pct the percent of feed crystallized and work the Gibbs energy change in J/mol feed. TL and Gamma refer to the 40 mol% feed, with Gamma evaluated at 830 K. The activity aK is evaluated at 0.582 and 900 K. The n, wrong_primary, rms and worst columns describe the retained liquidus readings or the fourteen reference comparisons. Errors in midpoint_liquids.csv are prediction minus measurement in K. The delta column is reconstructed liquidus minus midpoint in K.
