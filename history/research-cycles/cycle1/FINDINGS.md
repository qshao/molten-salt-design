# Cycle 1 | What a final melting assignment demands

## Decision

The most consequential failure is testable without the contested eutectic composition. For NaF–KF–CsF, if the four upper markers 749, 751, 752 and 754 truly measure equilibrium last melting at the plotted mole fractions, keeping the liquid of Study 38 or the project SP implementation while changing the solid energies cannot bring every error below 10 K within the current set of solid compositions. The necessary directional response is missing. Keep both cuts and all failures in the ledger. Confirm the composition convention and the upper-event identity before assigning a new force.

The independent LiF–NaF–RbF first-melting test is in [FACET.md](FACET.md). That proof depends on the solid surface. The new ordering test below instead allows arbitrary energies on specified solid compositions. Neither result identifies the microscopic mechanism.

## Data and limitations

[Dixon et al., Tables 7–8 and Figs. 8–10](https://www.osti.gov/servlets/purl/3028744) give a DTA eutectic at 851.2 K (Na/K/Cs fractions 0.24/0.21/0.55, ID 15) from [Garkushin et al.](https://doi.org/10.1134/S0036023617010041). Fig. 10a replots the same source at KF/CsF = 0.382. The upper markers are 874.75, 898.65 and 947.67 K at sodium fractions 0.1824, 0.2030 and 0.2530 (IDs 749–751). A separate low band is close to 852 K. Fig. 10b uses Dvoryanova at ratio 0.6525. Markers 752 and 754 are 874.10 K and 912.05 K at 0.2487 and 0.3009. Axes and centers are archived in overlap36/inputs/iso_axes.csv and iso_pixels.csv. The figure is a replot. Its calculated phase labels do not independently establish the measured phase or what a reported thermal event means. Experimental half-widths are unknown. Pixel and rounding stresses are scenarios. In particular a mislabeled axis, different composition basis, shared preparation bias or a kinetic effect can fall outside them.

## An ordering result for arbitrary smooth liquids

Use fixed pressure, homogeneous liquid, stable tangent Hessian and a single conventional final-melting boundary over the interval. At a common temperature between the two observed endpoints, a high-temperature feed B would still precipitate at least one solid y. A lower-temperature feed A would already be all liquid if both errors were smaller than the distances to that temperature. With molar liquid Gibbs function g and chemical potentials μ, D(x,y) = y·μ(x) − g_s(y). At the same T the solid energy cancels. We must have y·[μ(A)−μ(B)] < 0 for a winning y. Which solid wins can be unknown.

Along a path from B to A, the Gibbs–Duhem derivative is (y−x)ᵀ H_g dx. Use ideal metric Σ dx_i²/x_i and let κ be the ratio of largest to smallest eigenvalue of H_g in that metric on the tangent plane. Subtracting the midpoint eigenvalue times the identity bounds the rotation. The derivative is nonnegative whenever cos φ ≥ (κ−1)/(κ+1), with φ the ideal-metric angle between y−x and dx. Thus every path with this property rules out that particular y. Different directions can use different low-temperature feeds.

For host j and cyclic remaining species k,l use z = atanh √x_j and θ = atan √(x_k/x_l). Substitution gives metric 4(1−x_j)(dz²+dθ²). Join the data by a straight segment in these coordinates. For pure j the solid ray is horizontal. If Δz>0, the condition number required to reverse the ordering somewhere exceeds

    (r + √(1+r²))²,   r = Δz / |Δθ|.

For a solid with solute fraction u in species l, the ray slope is −u√x_j tan θ/(1−u−x_j). For decreasing θ, positive Δz and a positive denominator, bound its absolute value by the cap, final √x_j and initial tan θ. Test both extremes of the angular interval. This covers continuous solid solutions. The assumed solid set consists of NaF, KF with up to 5% NaF, and CsF with up to 25% KF, including both pure hosts. Any changed phase set, solubility beyond these limits or liquid demixing requires another test.

| Target | Feeds covering Na, K-rich and Cs-rich branches | Necessary peak κ | Error floor if below that κ |
|---|---|---:|---:|
| 750 | 15,752,749 | 3.7495 | 11.948 K |
| 750, plots alone | 752,752,749 | 2.5875 | 11.948 K |
| 751, plots alone | 754,752,749 | 2.6228 | 17.811 K |
| 751, plots ±4 pixels, ratio ±0.0005 | 754,752,749 | 1.7893 | 12.951 K |

The last row uses the midpoint 929.8185 K between the lowest allowed high marker and highest allowed low marker. [Continuous path enclosures](results/path_verdict.csv) give upper bounds 1.435 and 1.133 for Study 38 and SP. Uncertainty boxes permit independent marker movement in both directions with fixed axes. The 750 ordering becomes inconclusive with ±2 vertical pixels. The 751 result survives without ID 15. A large κ is necessary, insufficient on its own. The inequalities concern the upper markers, never the nearby lower arrests.

Run angles.py then path_certificate.py. The latter uses 64 subintervals per path, ideal covariance and determinant of the projected Hessian, directed interval evaluation and numerical derivative comparisons against both original codes. Subtracting a constant from all entries of the vector in the radial outer product preserves its tangent action. Common pure reference changes also cancel. The numerical bounds apply to fixed input constants without parameter uncertainty.

## Which compact polynomial extensions can be stopped?

At nominal A = 15 require all drives nonpositive at U = 861.2 K and T = 937.6715686 K. At B = 751 at least one drive must be positive at T. Add to Study 38 any polynomial vanishing on all three binary faces. On the simplex homogenize to degree n with each exponent positive, leaving (n−1)(n−2)/2 independent amplitudes. For a monomial x^k the coefficient in a drive is x^k(1−n+Σ k_i y_i/x_i). Curvature tests use the negative second directional derivative. Nonnegative combinations of necessary inequalities matching the target coefficient vector bound its drive from above without evaluating or fitting any unknown amplitudes. Matched rational weights cancel all amplitudes exactly. For each solution the drive plus RT times binary ideal entropy is affine in solute fraction, so endpoint bounds give a continuous bound by analytic maximization.

[Interval checks](results/branch_verified.csv) replay 64 nominal exclusions from rational support weights using independent scalar Gibbs derivatives. At degree six, allowing all ten amplitudes independently, the maximum drive is bounded above by −388 J/mol for an entropy correction and −358 J/mol for a temperature-independent energy correction. If every partial enthalpy change at A stays above −5 kJ/mol between U and T, Gibbs–Helmholtz bounds the increase relative to entropy scaling by 5000(T/U−1) J/mol. Even then the maximum is below −14 J/mol. This tests an assumed enthalpy limit. No such limit has been measured here. Removing the thermal constraint leaves the sodium branch unresolved. Degree six is sensitive to a two-pixel shift. See branch_shifts.csv for the specific paired horizontal and vertical changes. Tests with a wider tolerance are diagnostic only.

With independent functions H(x)−TS(x), [two-temperature verification](results/thermal_verified.csv) rules out every degree-five polynomial of that form if the continued liquid is convex at 750 and 1250 K. The closest branch remains at most −82 J/mol. Requiring convexity at 450 and 1500 K also excludes degree six with [denser probes](results/thermal6_verified.csv). The latter is a broader mathematical class than the coefficient budget. Convexity deep in the metastable region is a substantive assumption. The narrower degree-six tests remain inconclusive. All calculations preserve the original binary faces and solid equations. Failure of the dual search does not imply feasibility.

Run branch_panel.py, verify_branch.py, thermal_dual.py, verify_thermal.py and refine_thermal.py. The last script replays its own results. An empty bound means unresolved. No liquid parameters were estimated.

## Liquid stability

[Directed calculations](results/directed_published.csv) cover every composition of the five-cation simplex and every face for both separate halides from 450 to 1500 K. The label published denotes the archived implementation, without a claim of peer review. The extrapolate option applies its chemical rule to the six missing triple–halide combinations. The alternative uses the two-blocked-state choice. All three exceed 0.10 times the ideal tangent Hessian. Combining [stress runs](results/stress_curvature.csv) with [narrowed temperature bands](results/refine.csv) raises this to 0.20 for the archived and extrapolated models, with 38,845,005 and 85,894,710 successful-tree visits. The numerical search in extrema.csv finds chloride examples below 0.25. A subdivision limit alone establishes no instability.

Run directed.py, stress_curvature.py, refine.py and extrema.py in that order. The double precision curvature40 code was the pilot. The directed.cpp implementation expands each binary64 interval operation outwards. The attenuation uses the degree 9 and 10 alternating Taylor bounds at 1/128 of the argument and seven squarings. Log cosh uses the atanh series with a geometric remainder. Thermal pair coefficients are concave in reciprocal RT, so endpoint minima and midpoint tangent maxima suffice. For the radial term, fill the box in increasing and decreasing radius order. The code checks the ordering conditions. The negative square is worst at one endpoint. For each of 15 tangent sign patterns choose entrywise lower or upper bounds according to the sign of the product and verify positive LDL pivots on e_i−e_5. The ideal diagonal uses the upper fraction. Restriction to a face preserves the inequality. This covers a nominal liquid, without implying the liquid is globally preferred over solids, or that numerical constants describe the true material.

## A missing-solid alternative with testable composition limits

![Measured markers and possible solid compositions](results/composition.png)

At 929.85988 K and nominal feeds, each all-liquid feed i imposes [μ(i)−μ(751)]·y < 0 on the precipitate at 751. Take the closed inequalities for conservative bounds. Intersect these half-planes with y ≥ 0, Σy = 1 by [vertex enumeration and an independent linear program](missing_solid.py). Feeds 749, 752 and 754 alone imply the following marginal ranges. The endpoints of different columns need not occur together.

| Fixed liquid | y(Na) | y(K) | y(Cs) | Minimum stabilization below present dry hull |
|---|---|---|---|---:|
| Study 38 | 0.201–0.620 | 0–0.257 | 0.380–0.799 | 986 J/mol |
| SP | 0.212–0.582 | 0–0.260 | 0.418–0.788 | 1328 J/mol |

A supporting plane p of the original solid hull lies below it everywhere. Since a new winning solid must have g_s(y) < μ(751)·y, minimizing [p−μ(751)]·y over the allowed polygon gives the energy bound. These are numerical one-temperature limits for the adopted references. The energy comparison assumes the original solids remain available.

A Na–Cs binary phase is the last possible binary. The NaF–CsF symbol 71 (905.80 K, [open square in Lipkina Fig. 6](https://ars.els-cdn.com/content/image/1-s2.0-S0022311522003877-gr6_lrg.jpg)) would require both its Na and Cs liquid chemical potentials to support the same solid at this T. Each exceeds its counterpart in feed 751 by more than 0.93 kJ/mol for both liquids. That excludes a Na–Cs binary winner if this point is a comparable upper endpoint. [Other alternatives](results/missing_NC.csv) include ID 76. It applies only to the exact binary face. No positive lower bound on potassium content follows for a ternary phase.

Thus search for Na and Cs together with K in a primary crystal at this composition if the reported order survives source verification. A simple adjustment to existing binary solid energies cannot do this. No new crystal has been observed or inferred uniquely. Changing the liquid, reassigning an event, or a composition-label discrepancy remain viable explanations.
