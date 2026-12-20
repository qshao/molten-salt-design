# Enthalpy of mixing and KCl saturation

The LiCl–KCl case in the [paper](../paper/manuscript.pdf) examines how closely the enthalpy of mixing constrains KCl crystallization. Two independent internal AI reviews of revision `0446300` reproduced the 4.79 K liquidus separation and equilibrium solid fraction. This revision incorporates their comments on the asymmetry of the driving-force range and the interpretation of the calorimetry. Earlier [review notes](SECOND_REVIEW.md) document the development of the paired liquids.

## Interpreting Table 1

Panel (a) isolates the change from adding the five calorimetric transfers to the other thirteen mixtures. W is the range width of the KCl chemical potential relative to pure solid KCl at 830 K. The code combines numerical examples with outer bounds from continuous integral inequalities. At L = 12 it obtains a reduction of about 11–13%. With the curvature limits doubled, the reduction falls to 2–5%. The same reduction cannot be assumed for other temperatures or compositions.

At L = 12 the upper limit falls by 53.50–64.32 J/mol and the lower rises by 17.73–20.60 J/mol. The [middle-transfer contrasts](../results/transfer_contrasts.csv) exclude the two thermal examples independently of the pure references. The [sensitivity calculations](../results/transfer_sensitivity.csv) give a width reduction of 8.58–9.03% when earlier arrests are omitted. Restoring the omitted 40 mol% sample under the original assumptions forces the KCl driving force below zero at 830 K.

Panel (b) keeps the enthalpy curve of pair 3 in Table S18. Fixing the value of the molar entropy of mixing at 40 mol% LiCl reduces the demonstrated liquidus separation from 8.06 K to 4.79 K. The corresponding outer limits on the widths are 8.0650 and 4.934 K. The narrower calculation still allows both phase predictions. Equality of curvature has little additional influence in this example. A separate curve in Table S18 permits a larger separation, which explains why the three rows of that table cannot partition model uncertainty.

## Experimental interpretation

The normalized table composition for the first mixed transfer is 250/999. At the reported preparation composition of 0.251, A and B [exceed the tolerance](../results/first_transfer.csv) by 15.51 J/mol. Section S8 distinguishes the new pair with redetermined functions from the old curves. The refit preserves opposite phase predictions.

All three mixture residuals in A and B nearly exhaust their respective half-widths. A second construction keeps their magnitudes below 92% while preserving phase disagreement. The remaining temperature residuals still approach the imposed limits. The evidence supports possible differences under the adopted uncertainty assumptions. The closeness of one curve to the omitted reading also depends on nominal composition.

Table S19 distinguishes melting at the invariant, complete melting with a liquid baseline, and heating to the last crystal. These are different heat balances. The DSC integral alone does not uniquely establish the contribution of each event. The separate case with positive excess heat capacity remains a sensitivity calculation.

## Reproduction

Follow the [environment instructions](../README.md). Run `make revision paper` to regenerate all article results and graphics. To repeat just the matched calculations from the saved curves, run `python tools/matched.py` and `python -m unittest discover -s tests -p test_matched.py`. The [release guide](RELEASE.md) indexes the outputs. The [implementation](../src/saltbounds/matched.py) uses the existing liquid representation, stability tests and thermodynamic bounds.
