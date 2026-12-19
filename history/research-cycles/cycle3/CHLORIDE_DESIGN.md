# NaCl–RbCl | A comparator and a molecular test

Goals set after inspecting the historical and Kang records and the existing reference errors. These are retrospective tests. The benchmark and thresholds stay fixed.

## Published assessment

Reconstruct the [Kang et al. assessment](https://www.mdpi.com/1996-1944/15/18/6411) using [Pelton et al. equations 7 to 10](https://users.encs.concordia.ca/~tmg/images/3/3a/Modified_Quasichemical_Model-part_1.pdf#page=1) for equal coordination Z. The liquid has six published numbers, with no coefficient optimization. The project has previously used Z=6 in this reduction. Check Z=4 and 12 as controls. The heat ordinate near −850 as a number and the independent scale of the [measurements as summarized in Sangster and Pelton, p.523](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=16) are consistent with Z near 6. The calorimetry is from 1965. Preserve the literal printed units separately.

Apply the published terminal solid expressions under common standards and compare with the current terminal solutions. Evaluate Table 2 pure functions separately as a reproduction check, never as a change of the model anchors. Compare predicted invariant, terminal solubilities, original measurements and 1970 redrawn symbols with the published assessment. Assess liquid activities independently of the solid selection. An assessment using all these data cannot serve as an independent test.

## Entropy hypothesis

Independent heat information approximately fixes the integral excess enthalpy at 1083.15 K. Test the constant enthalpy approximation using the historical two-coefficient equation. Include a heat-only control, the published SP entropy, ideal mixing, Study 38 and the reconstructed modern assessment. Instead of adjusting caloric coefficients to individual liquidus temperatures, ask how many local configurations must be lost to create the required entropy on both sides of the eutectic. For random three-site motifs with two Rb and one Na, test removing j of six equal statistical orientations for j in 1, 2, 3. Also test the opposite direction and both. The six choices are a coarse-grained model of an octahedral environment. There is no direct evidence for six equivalent sites in this melt. For probabilities p and q of Na and Rb draws use

    Z(p,q) = 1 − (j/6) [3 p q² I_R + 3 q p² I_N]
    g_loss/(RT) = max_{p+q=1} [−3 D(x‖(p,q)) − ln Z(p,q)] / 3.

Test an independent-shell control at p=x_Na as well as the mean-conserving solution. A constrained tilt is the statistical mechanics of disjoint triplets conditioned on overall composition. The partition remains positive. Favoring the penalty on Na in the larger Rb environment is motivated by asymmetry of available volume. Size alone does not prove the sign. All cases are fixed discrete tests, with two borrowed heat coefficients plus shell size, number of orientations, penalty count, directional choice and conservation switch. No continuous fit. The pure limits and binary heat derivatives must be preserved.

Rank the discrete family using only the historical chloride points. Test that selection on the two protocols of the newer DSC experiment, including maximum error across all 15 upper readings. Show the effect on mixing heat, Na activity, terminal solubilities, curvature and number of phase switches. Test the consequences of the selected binary on each larger system containing this pair using the same symmetric embedding. Retain all non-target rows. Count all inherited terms in the global hybrid and flag any over-budget exchanges as sensitivity tests. A low binary RMS alone cannot justify a multicomponent change.
