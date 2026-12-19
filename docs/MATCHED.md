# Enthalpy of mixing and KCl saturation

Two independent internal AI reviews of revision `0a2ae4c` reproduced the 4.79 K liquidus separation and the equilibrium solid fraction. Both recommended revision. The [paper](../paper/manuscript.pdf) keeps one question about how closely the enthalpy of mixing constrains KCl crystallization. Earlier [review notes](SECOND_REVIEW.md) document the development of the paired liquids.

## Interpreting Table 1

Panel (a) isolates the change from adding the five calorimetric transfers to the other thirteen mixtures. W is the range width of the KCl chemical potential relative to pure solid KCl at 830 K. The code combines numerical examples with outer bounds from continuous integral inequalities. At L = 12 it obtains a reduction of about 11–13%. With the curvature limits doubled, the reduction falls to 2–5%. The same reduction cannot be assumed for other temperatures or compositions.

Panel (b) keeps the enthalpy curve of pair 3 in Table S11. Fixing the value of the molar entropy of mixing at 40 mol% LiCl reduces the demonstrated liquidus separation from 8.06 K to 4.79 K. The corresponding outer limits on the widths are 8.0650 and 4.934 K. The narrower calculation still allows both phase predictions. Equality of curvature has little additional influence in this example. A separate curve in Table S11 permits a larger separation, which explains why the three rows of that table cannot partition model uncertainty.

## Experimental interpretation

All three mixture residuals in A and B nearly exhaust their respective half-widths. A second construction keeps their magnitudes below 92% while preserving phase disagreement. The remaining temperature residuals still approach the imposed limits. The evidence supports possible differences under the adopted uncertainty assumptions. The closeness of one curve to the omitted reading also depends on nominal composition.

Table S12 distinguishes melting at the invariant, complete melting with a liquid baseline, and heating to the last crystal. These are different heat balances. The DSC integral alone does not uniquely establish the contribution of each event. The separate case with positive excess heat capacity remains a sensitivity calculation.

## Reproduction

Follow the [environment instructions](../README.md). Run `make revision paper` to regenerate all article results and graphics. To repeat just the matched calculations from the saved curves, run `python tools/matched.py` and `python -m unittest discover -s tests -p test_matched.py`. The [release guide](RELEASE.md) indexes the outputs. The [implementation](../src/saltbounds/matched.py) uses the existing liquid representation, stability tests and thermodynamic bounds.
