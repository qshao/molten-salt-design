# A falsifiable activity comparison for LiCl–KCl

[Protocol](PLAN.md) · [Two-parent search](pair.py) · [Four-way search](four.py) · [Interval verifier](check_pair.py) · [Two-temperature design](ratio.py)

## Measure a change in exchange chemical potential

Consider the two liquid compositions a<b at a common temperature, x the fraction of LiCl. Define the observable in mV by

    V(a,b,T) = [(μ_LiCl−μ_KCl) at b − (μ_LiCl−μ_KCl) at a]/96.485
             = (RT/96.485) ln { [a_LiCl/a_KCl]_b / [a_LiCl/a_KCl]_a }.

Energies are J/mol. The activity ratio of ratios is independent of pure standards and of any additive affine term in the mixing Gibbs function at this T. A single dilute Li measurement tests it poorly. In a stable homogeneous liquid the exchange potential increases with x. To propagate independent sample uncertainty ±δ, use composition pairs (a+δ,b−δ) and (a−δ,b+δ) for the two extremes. This is an exact monotonicity statement for stable liquids. The pure terms need never be measured.

Possible implementations are conditional on independent experimental validation.

- With matched reversible cation probes at precisely the same two locations, use E_Li−E_K, both differences taken in the same direction. Any common junction voltage cancels, since μ̃_Li−μ̃_K=μ_LiCl−μ_KCl. At zero current one obtains F dE_Li=t_K d(μ_LiCl−μ_KCl) and F dE_K=−t_Li d(μ_LiCl−μ_KCl). Composition-dependent factors cancel. Each pair of electrodes must have unchanged reference activity and a verified response at both feeds. A drift that differs between probes remains. A reversible anion probe with constant reference has the opposite sign on the anion potential. Thus E_Li−E_Cl gives the change in neutral LiCl potential alone, which would help test the [reported cell](EMF.md).
- Alternatively, at equilibrium with the same gas standards use the ratio of **neutral monomer fugacities** LiCl/KCl above each composition. A constant response ratio cancels at the same temperature. Total vapor pressure, an ion current, or a ratio of unresolved fragments is insufficient. A [Knudsen mass spectrometry study](https://doi.org/10.1007/s11669-023-01053-z) of related salts illustrates dimer and calibration issues. See also the [method review](https://doi.org/10.1002/rcm.9744). Neither supplies the two-feed observable here.
- [100 algebra and integration tests](../results/forecast/pair_controls.csv) with arbitrary offsets and nonconstant transport verify the identities. They establish no actual cell performance. The neutral fugacity or activity comparison is the target, regardless of measurement technique.

## Where predictions differ

The [preset .582 to .95 pair](../results/forecast/pair.csv) is particularly informative. At 913.15 K the direct LiCl signal differs by .105 mV at .95 between SP and Study 38. In contrast, the exchange **difference** across these two feeds gives the following predictions, in mV.

| Feed tolerance | Study 38 | SP | Remaining gap | Max symmetric error on V for separation |
|---:|---:|---:|---:|---:|
| Exact | 320.92 | 335.11 | 14.19 | <7.09 |
| .001 | 318.33–323.54 | 332.44–337.81 | 8.90 | <4.45 |
| .002 | 315.77–326.19 | 329.80–340.54 | 3.61 | <1.80 |
| .005 | 308.26–334.36 | 322.06–348.95 | Overlap | — |

At ±.001 the neutral ratios are about 57.13–61.05 and 68.35–73.19. The gap is close to the largest on a .001 composition grid from .35 to .95. Unrestricted vapor response, individual electrode offsets, thermal gradients and assay change could easily dominate the differences. Required accuracy is on the **final combined quantity**. With two independent bounded artifacts each ±r the worst-case allowance is 2r.

A second question separates the two inherited liquids from all stable liquids in the [fixed-heat entropy class](BASIN.md) with L≤24 and the [balanced two-field class](JOINT.md) with L≤12. Both diagnostic classes use all 14 liquidus widths, the latter also uses the three printed heat widths. Neither was given an exchange value. Evaluate both extrema by adding a linear objective involving four partial potentials to each moment test. The [independent verifier](check_pair.py) clears the initial curvatures with rational weights and checks positive margins without relying on the solver. Bounds are necessary, and can be wider than the attainable range under the additional stability requirement.

The best minimum separation among [351 pairs](../results/forecast/four.csv) on a .025 grid from .30 to .95 at 1070.51 K, for ±.001 assays, occurs from **x=.400 to .575**. This is an exploratory design based entirely on model differences. The [verified outer endpoints](../results/forecast/four_checked.csv) use the same feeds, including assay error. The same method checks [160 other endpoints](../results/forecast/pair_checked.csv).

| Hypothesis | V in mV, rounded outward |
|---|---:|
| SP | 107.68–110.21 |
| Study 38 | 112.84–115.49 |
| Fixed heat with unknown excess entropy | 118.20–125.72 |
| Joint with printed heat widths | 129.14–139.81 |

This permits discrimination in the stated four-way problem with <1.32 mV total residual error (about 1.4% on the final ratio of ratios), assuming exact temperature. **A shared-reference interpretation of the drops changes the problem.** It widens the last numerical interval to 120.54–167.28, overlapping the fixed-heat range. Even 25% inflation of the printed heat widths gives 125.35–140.27. At ±.002 assay the smallest two-parent gap at this design is only .064 mV. A value outside every range falsifies their joint assumptions, subject to experimental controls. No observed value has been used to select a winner. [Stresses](../results/forecast/four_best.csv).

## Two temperatures as a differential calorimeter

Use identical feeds u,v at two temperatures t<s. Gibbs–Helmholtz gives

    Y = −96.485 [s V(u,v,t) − t V(u,v,s)] / [2(v−u)(s−t)]
      = average over temperatures of −[H′(v)−H′(u)]/[2(v−u)].

The average uses weight T⁻² normalized between t and s. At each T this is −½ of the mean of H″ over a **uniform** interval. The [reference-free calorimeter contrast](DROP.md) at U=1070.51 K uses a triangle. A direct way to approximate the triangle measurement is to average exchange potentials over each adjacent interval [a,b] and [b,c] of the three mixtures. The first mean minus the second, divided by c−a, gives the negative second divided difference in Gibbs energy. Apply Gibbs–Helmholtz to it. With n midpoint samples on each interval, a uniform K bound on |H‴| throughout both temperatures and the intermediate liquid gives a worst quadrature error

    K [(b−a)²+(c−b)²] / [24 n²(c−a)].

The ideal mixing term cancels exactly between temperatures. With K=100 kJ/mol the errors are bounded by 1191.05/n² J/mol. [Quadrature tests](../results/forecast/ratio_quad.csv).

**Two feeds only.** Choose u,v to minimize the transport distance from the triangle. Numerical optimization gives about .37171 and .69953. At the rounded **.372 and .700** the rigorous piecewise quadratic integral bound on W₁ is .01150. The ordinary two midpoints give .02383. With |H‴(U)|≤100 kJ/mol the spatial discrepancy at the rounded feeds is therefore at most 575 J/mol. This bound uses exact composition for the exchange pair. A common shift of both absolute calorimetric standards disappears.

Select t=980 K and s≈1172.51737 K so ln(s/t)/(1/t−1/s)=U. Any linear temperature dependence of this uniform contrast now averages to its value at U. A bound h₂ on its absolute second temperature derivative gives a remaining error of at most h₂(ts−U²)/2, from Taylor's theorem and the weighted second moment ts. At an assumed h₂=.25 J/(mol K²) this is about 384.42 J/mol. Both spatial and thermal scales are illustrative. Temperature calibration, changing specimen composition and common pressure remain separate conditions.

| Quantity for .372 → .700 | Study 38 | SP |
|---|---:|---:|
| V at 980 K, mV | 210.24 | 206.06 |
| V at 1172.51737 K, mV | 230.60 | 222.77 |
| Y, kJ/mol | −15.678 | −17.799 |
| Exact model triangle at U, kJ/mol | −15.629 | −17.794 |

The predicted Y difference requires each V within .644 mV for worst-case separation at exact feeds. The corner stress at ±.001 with the same specimens at both temperatures gives .583 mV approximately. These are model-based design values. They make no guarantee about real uncertainty. At the nominal drop assays assume the observed negative contrast is no more negative than −14.2861 kJ/mol. If exchange observations were centered on Study 38, the 575+384.42 allowance would leave only about 433 J/mol or .263 mV per temperature. Even ±.0005 mole uncertainty on the **drops** erases that margin. If centered on SP the nominal margin is about 2554 J/mol and survives ±.001 drop assay with .716 mV per temperature. Wider calibration, thermal and reference uncertainty can remove it. [Predictions](../results/forecast/ratio.csv) · [Corner stresses](../results/forecast/ratio_scores.csv) · [Thermal sensitivities](../results/forecast/ratio_uncertainty.csv).

**Priority.** The single-temperature two-parent comparison tolerates substantially more error and is the cleanest first test. Confirm the neutral ratios, invariance of calibration and assay precision from existing evidence before interpreting a measured shape. The four-way and two-temperature designs would then distinguish which assumptions deserve refinement.
