# A three-point test for a sharp shoulder

A two-point test can require large curvature. A third observation can require a rapid return from that curvature. In a binary, Gibbs–Duhem gives a particularly simple integral test. It uses a single composition derivative more than the [earlier Hessian test](../../validation/METHOD.md). All concentrations below are neutral formula unit mole fractions.

## Which temperatures

Take three liquidus measurements a < b < z. At a and z the sample must be fully liquid by temperatures A and C. At b the sample must still be below final melting at B, where A < B < C. Use the strict 10 K rule by adding 10 to the first and third measurements, subtracting 10 from the middle measurement. Require one stable homogeneous liquid, ordinary upper crossings and decreasing fixed-solid drives on heating at a. Assume every solid has first-species fraction s ≤ a or s = 1 in the relevant interval. The same argument works if possible intermediate competitors have independently verified nonpositive drive at (b,B).

Use p for the dimensionless liquid partial mixing potentials and d_s(x,T) for the precipitation drive in RT units. For k = (gᴱ)″ with gᴱ the excess Gibbs function divided by RT,

    ∂d_s/∂x = (s−x)[1/(x(1−x)) + k(x,T)].

For s ≤ a the derivative is nonpositive over [a,b] by stability. These solids cannot have positive drive at b,B. Consequently the pure first solid must have positive drive there. This last step uses the absence of liquid instability and of alternative non-equilibrium events. No invariant condition is used at a. All statements for zero tolerance use non-strict inequalities with strict disappearance of the other solids ensured by heating.

## Two neighboring weighted means

At B let Q = d₁(a,A)−d₁(a,B) and P = d₁(z,B)−d₁(z,C). A lower bound on Q and an upper bound on P suffice. They are integrals of the partial transfer enthalpy (liquid minus pure solid) over inverse temperature divided by R. A valid constant bracket [h₋,h₊] gives Q≥h₋(1/A−1/B)/R and P≤h₊(1/B−1/C)/R. These assumptions concern **total transfer heat**, including fusion. An alternative z=1 uses P equal to the exact pure drive at B since the pure partial mixing potential is zero there.

Write V(x,y) = (y−x)[1−(x+y)/2] and u(x,y) = ∫t(1−t)dt / V on that interval. For weighted mean k̄ using density (1−t)/V,

    k̄(a,b) ≥ [Q−ln(b/a)] / V(a,b) = m₁
    k̄(b,z) ≤ [P−ln(z/b)] / V(b,z) = m₂.

Take independent samples from the left and right weighting measures. Every right sample exceeds the left. Thus an L-Lipschitz k requires

    L ≥ (m₁−m₂) / [u(b,z)−u(a,b)].

A descending affine k attains the mean-difference inequality. This does not show existence of a globally stable liquid with prescribed solid supports. Also the maximum ratio M of total curvature to the ideal must be at least Q/ln(b/a). Neither test assumes a measured derivative. They test existence of a liquid with a specified regularity.

## Example

Use x(LiCl) in LiCl–CsCl. The [Janz compilation](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds61p1.pdf#page=38) entry 1564 cites Bukhalova and Sementsova (1965) for a limiting binary in a reciprocal system. It gives .595 and 306 °C. [Sangster and Pelton, pp. 521–522](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=14) list 306–332 °C as reported eutectics and used Dergunov (1951) for their liquidus. These include .585 at 332 °C for Dergunov. Read the latter's replotted upper markers as in the original ledger. In order a,b,z use ids 8,183,184 at .595,.600,.6256, with 579.15,616.3204,639.3781 K. A=589.15, B=606.3204, C=649.3781 K. Include other choices through id 192 and the pure endpoint as additional constraints. Multiple overlapping tests are not independent data.

| Thermal assumption | Required M at B | Required L at B | Third feed giving displayed L |
|---|---:|---:|---|
| Study 38 thermal changes | 8.27 | 1115.87 | .6256 |
| Project SP thermal changes | 8.86 | 1218.20 | .6256 |
| 8–20 kJ/mol | 5.53 | 120.45 | .6752 |
| 6–25 kJ/mol | 4.15 | 35.33 | pure |
| 4–30 kJ/mol | 2.76 | no positive result | — |

Here the third feed is chosen for the strongest necessary bound among all the listed observations. The first two L requirements compare to whole-edge values of 12.58 and 32.85 for the corresponding controls. The range 8–20 embraces sampled control heats near these feeds. It is an assumption, without a measured confidence level. In particular the 8–20 constraint needs the lower bound only on the short left thermal segment and upper bound on the right segment ending at 694.49 K for id 186. Output in [all triples](../results/binary/triple.csv), [maxima](../results/binary/triple_max.csv) and [controls](../results/binary/triple_controls.csv). The control M maxima are grid samples. L is calculated analytically. The [script](triple.py) includes 500 numerical affine equality checks.

## Robustness and interpretation

With only ±.0005 at the first feed and 8–20 kJ/mol, L≥69.86. Adding one independent pixel on the two replot centers reduces the reported lower bound to 19.38. A pixel each on axes and centers removes a positive L conclusion. With ±.005 at the first feed the nominal b need no longer lie strictly to the right. For a fixed pure-LiCl last solid the ordering b>a is forced by positive Q and stability. When order is uncertain the first argument excluding other solids no longer works. Rows flagged order=False require the pure-LiCl assignment separately.

Stress calculations widen pixel readings independently using the 625 × 399 axes over 1 mole fraction and 400 K. This overbounds common shifts. Use the smallest a, largest b and smallest z for logs, the largest V on the left and smallest on the right for positive numerators. For negative right numerator use largest V. A negative left numerator gives no Lipschitz conclusion here. Use u increasing in both endpoints to overbound the separation. No probabilistic error bars were reported for these data. Small unknown differences in feed or phase can therefore materially change the conclusion.

[Ortner et al.](https://doi.org/10.1002/ejic.201900774) show an additional phase CsLi₂Cl₃ at x=2/3. The exclusion assumes it cannot precipitate at B. Their proposed diagram places it below 588 K. At B, disappearance by decomposition into a lower solid tie suffices. Near 588 K they attribute a signal to a solid-state reaction and near 606 K to eutectic melting. This is a warning against interpreting every thermal arrest as final melting. It does not establish what happened in the 1965 sample. All ledger entries remain.
