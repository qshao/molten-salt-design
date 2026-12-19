# What a Li electrode can tell us about an equilibrium model

[Direct and transport calculations](emf.py) · [Terminal check](terminal_emf.py) · [Group size search](emfsize.py) · [Independent check](check_emfsize.py) · [Tables](../results/forecast)

## The measurement and its interpretation

[Lichtenstein et al., Fig. 2](https://iopscience.iop.org/article/10.1149/1945-7111/adee4a/pdf#page=2) report a cell voltage of −1.74 mV at 640 °C for nominal x=.95 LiCl in KCl relative to pure liquid LiCl. The cell uses 65 mol% Li in Bi, BN, and an intervening salt bridge. The authors infer a Li complex activity near .98. A duplicate difference of .07 mV and the saturated control of .01 mV at 510 °C provide useful checks. Neither bounds the junction potential nor the systematic error at the upper temperature. A 1.01 mV duplicate difference in another mixed-anion experiment should not be assigned here either.

The models give the chemical potential of **neutral LiCl** relative to its pure liquid. Its conversion to a voltage uses the assumptions below. With z=1−x, U=913.15 K, D(z,U)=−ln a_LiCl and q=RU/96.485 mV, the simplest mapping gives V=−qD. A stable liquid requires D nondecreasing in z by Gibbs–Duhem. Write the reduced Gibbs of mixing as g. Then D′=z g″ and D(0)=0.

| Reference or conditional reconstruction | −qD, mV | Illustrative transport, mV | x needed to reach −1.74 with transport |
|---|---:|---:|---:|
| Ideal solution | −4.036 | −3.410 | .9738 |
| Study 38 | −4.448 | −3.761 | .9751 |
| SP | −4.552 | −3.850 | .9754 |
| [Basin construction](BASIN.md) | −4.681 | −3.960 | .9757 |
| [Joint construction](JOINT.md) | −4.576 | −3.871 | .9754 |

These values use no voltage calibration. Allowing all entropy corrections of third derivative ≤24 compatible with the 14 interior Basin liquidus widths gives numerical outer limits within about −4.79 to −4.34 mV for each of the three parents in [the table](../results/forecast/emf_bounds.csv). At joint scale 12 with the stated heat scenario the corresponding n=8 range is −4.76 to −4.33. These numerical optimizations are distinct from the verified size bounds below.

## A transport sensitivity

In an isothermal common-anion diffusion model with no convection or electrode offset, use the chloride frame and zero current. With t the cation transport fractions,

    t_Li dμ̃_Li + t_K dμ̃_K = 0,    μ̃_i = μ_iCl − μ̃_Cl,
    F dE_Li = dμ̃_Li = (t_K/z) dμ_LiCl.

The second relation uses Gibbs–Duhem on the neutral binary. For internal mobilities the factor t_K/z is u_K divided by the composition-weighted mean, or 1−(1−z)ε where ε is the relative difference. [913 K mobility data, Tables 1 and 2](https://doi.org/10.1021/je900866q) give magnitudes about .17 at z=.0323 (recalculation of older data with reversed sign convention), .099 at .053 and .092 at .057. Integrate the voltage differential with linear interpolation and constant ε below the first point. This gives about .846 of the original nonideal voltage. Extrapolation to pure salt, the actual bridge geometry, time dependence, local composition and thermal offsets all matter. No direct transfer factor was measured for this particular cell. See also the [transport review](https://www.jstage.jst.go.jp/article/electrochemistry/94/11/94_26-00075/_html/-char/en). [Behl's abstract](https://books.google.com/books/about/Thermodynamics_of_Molten_Mixtures_of_Lit.html?id=UGTo0QEACAAJ) covers up to .90 and uses chloride electrodes with transference. It supplies no .95 neutral activity here.

Use f as an assumed lower bound on the effective transport factor, o as a possible absolute offset in mV. Then D(.05,U)≤d=(1.74+o)/(fq). The values below are stress tests, including f=.8. The .07 allowance is illustrative only.

## A phase boundary is a one-sided activity measurement

If the liquid at KCl fraction w is stable against pure LiCl crystal by temperature A, then

    D(w,U) ≥ ΔG_fus,LiCl(A)/(RA) − B(1/A−1/U)/R = d+δ.

This uses the [project pure standard](certify_basin.py), the liquid path from A to U and partial mixing enthalpy **at least −B** in its inverse-temperature average. Indeed ∂D/∂(1/T)=−H̄_mix,LiCl/R. Any extra solid competitor leaves the pure test necessary. There is no need to know which crystal melted last.

**A direct check near .95.** The historical point 157 in the [SP replot, Fig. 12](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=13) is attributed to ref. 33. The center at (651,205) in the archived crop gives x=(651−48)/631=.955626 and T=1073.15−(205−22)500/426=858.36 K. Allow three pixels on both axes and 10 K upward. Then x≥.9508716, A≤871.89 K. Since w≤.05, stability requires D(w,U)≤D(.05,U). With f=.8 and o=.07 this needs B above 908 J/mol, or a remaining voltage discrepancy of about .160 mV if B=500. The two inherited liquids give only about −36 to −37 J/mol at the nominal composition. **One additional horizontal pixel, axis calibration or a small assay shift can lose the ordering.** The [table](../results/forecast/terminal_emf.csv) records the order flag. Ignore the conditional discrepancy when it is false.

**A second check with measured spacing.** Use [Basin](https://xylenepower.com/LiClKClEutectic.pdf#page=1) at w=.10 and 841.15±2 K, hence A=843.15 K. For independent feed errors up to Δ use z=.05−Δ, w=.10+Δ. Evaluate the enthalpy condition at the true phase feed and extend the two activity inequalities at U by monotonicity. Define k=g″−1/[z(1−z)]. Then

    2[D(z) + ln(1−z)]/z² = ∫₀¹ 2r k(zr) dr.

If k has Lipschitz constant L the two averages differ by at most 2L(w−z)/3. Subtract the upper estimate at z from the lower estimate at w to obtain the L floor. An affine k attains it for these two constraints. For k=k₀+Lz the total curvature exceeds k₀+1+2√L, positive in the listed cases. Endpoint values of g can be set by an affine integration term. This proves sharpness at one temperature for this pair of bounds alone. For the direct mapping with B=0 the mean curvature relative to ideal changes from at most .431 to at least 1.944 on the adjacent intervals. The corresponding L exceeds 831. With B=.25 kJ/mol (the parents give about −.19 kJ/mol at x=.9) the large requirement persists. L here refers to total excess curvature, while the value 24 in the reconstruction tests applies to the correction only.

## Minimum size in a restricted molecular class

Consider an equilibrated ideal mixture of groups with m neutral units, k of them KCl. Permit arbitrary positive standard weights. Use [the same normalization as the binary size test](../binary/SOLUTE.md). Follow the liquid between the exact D levels d and d+δ. The K fractions there must be ≥z and ≤w. Gibbs–Duhem gives the change u in the reduced K-for-Li exchange potential in [δ/w,δ/z]. If P are the group probabilities at the lower level then P times h=exp(ku−mδ) are the probabilities at the upper level. The following four rows must have P-weighted sums zero, zero, nonpositive and nonpositive respectively,

    1_{k=0} exp(md) − 1,   1−h,   mz−k,   h(k−mw).

The first row imposes the pure LiCl normalization. The pure KCl end fixes a free exchange origin uniquely by positivity and the presence of all-K groups. For an exclusion take a linear combination with the last two multipliers nonnegative. Strict positivity of every column at both ends of a u subinterval excludes it, because a column is affine in its own exponential. The [independent verifier](check_emfsize.py) checks dyadic coverage and all signs using rational coefficients and 53-digit interval arithmetic. Rescaling each column by 1/(1+h) keeps large groups numerically tractable. For existence use all four rows as equalities, give every rescaled group unit weight, then add positive weights on four selected groups by Cramer's rule and normalize. The exact solutions have positive weight on every allowed count. The lower tests check every smaller equal size individually. Allowing all sizes up to a cap gives nested sets in closure.

| f | o, mV | Δ | B, J/mol | minimum cap, mixed sizes | minimum equal size |
|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0, 250 or 500 | 32 | 35 |
| .8 | .07 | 0 | 250 | 22 | 27 |
| .8 | .07 | .005 | 2000 | 11 | 15 |
| .8 | .07 | .005 | 5000 | 5 | 7 |
| .8 | 1 | .005 | 2000 | 4 | 6 |

See [all 15 cases](../results/forecast/emfsize_checked.csv) and [shape thresholds](../results/forecast/emf_shape.csv). These minima refer to the two inequalities at U. They give no full thermal model and make no claim about physical cluster size. Intergroup interactions, changed composition, electrode drift, transport and enthalpy error can all alter the answer. A very large inferred ideal group is a reason to test the voltage interpretation first.
