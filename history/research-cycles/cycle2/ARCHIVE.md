# One Oak Ridge program, two versions of the LiF–RbF diagram

This audit supplements the locked ledger. Upper and lower denote plot positions. In the calculations the upper mark represents final melting on heating, equivalently first freezing at equilibrium. The lower mark represents first melting on heating. None of the symbols provides an original time trace.

## Source resolution

- [ORNL-1170, report for the period ending December 10, 1951, printed pp. 85–87](https://moltensalt.org/references/static/downloads/pdf/ORNL-1170.pdf#page=104) Figs. 10.2, 10.4–10.6. SHA256 7caca8285bee8e6df3593fb395751e509c1a838d73c3a15d400c19f0c6d72959. The earlier report describes a simple LiF–RbF eutectic at 42 mol% LiF and 470 ± 10 °C. The LiF–KF–RbF preliminary minimum is 440 ± 10 °C at 40/32.5/27.5. The NaF–KF–RbF minimum is 621 ± 10 °C at 21/5/74. The report warns about the incomplete LiF–KF–RbF contours and discusses K/Rb solid solutions in the Na system. The LiF–NaF–RbF point near 42/6/52 is explicitly called a eutectic at about 425 °C.
- [ORNL-2548, printed p. 16 and pp. 22–24](https://moltensalt.org/references/static/downloads/pdf/ORNL-2548.pdf#page=22) §§3.3, 3.9–3.11. SHA256 90d2e4ef1042c15c204bf28d23f30d6d437fda6e5fa868469aced2ff5c0436f6. The binary diagram credits 1951–54 work and the ternaries credit 1951. The later compilation explicitly calls **all three ternary minima eutectics**, the classification preserved in the cycle 1 table for IDs 522–524. For 522 the later temperature is 430 ± 10 °C, 5 K above the earlier one. It flags the unresolved ternary peritectic. For 523 and 524 the earlier wording establishes a melting minimum, with no explicit first-vs-last identification or proof of an invariant. This qualifies the later label. Treat the two reports as one lineage. There is no basis to reassign 524 to a solidus on residual size, to treat the 5 K difference as a second experiment or to add widths to unlabelled symbols.
- [Sangster and Pelton, p. 516, Fig. 3 and text](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=8). PDF SHA256 0ba2ff653f71853467e56b408154806ef58ccce195b991d661de8058a55a5db3. The binary peritectic reads **457 °C in the prose but 475 °C in Fig. 3**. ORNL-2548 Table §3.3 gives 475 °C and 47 mol% LiF, with a separate 470 °C and 44 mol% eutectic. Use this table for the two-contact audit, preserving both readings. SP's own calculated peritectic using the project implementation is 475.11 °C. Appendix Table A4 gives both the fusion and formation representations of LiRbF₂. We keep the archived formation representation relative to pure liquids throughout. The review discusses problems with the Li-rich data and states that these points contributed to their assessment.

## Rereading protocol

Use Poppler with the PDFs identified above. The following commands produce the views used for circular symbol centers. All coordinates in historical.py use each crop's upper-left corner. The two original PDFs can be rechecked separately. Only transcribed marks, numerical reconstructions and audit code are distributed here.

~~~sh
pdftoppm -f 104 -l 104 -scale-to 4350 -x 1770 -y 2810 -W 1350 -H 840 -png ORNL-1170.pdf first
pdftoppm -f 22 -l 22 -scale-to 3750 -x 440 -y 1730 -W 1500 -H 1030 -png ORNL-2548.pdf later
python historical.py
python ordering_lr.py
~~~

Include visible internal symbols. Exclude pure endpoints, fitted curves, corners and line intersections. In the later plot the points near 40 and 45% on the horizontal band are counted as lower marks only. We do not score an additional liquidus from those marks. The near-46% upper circle in the early plot is very close to the arrest and carries event uncertainty. The ordering test uses none of these ambiguous marks. Temperatures are interpolated between the 400 and 900 °C frame lines with a linear correction for scan tilt. The later x span ends at the 70% grid line. Use measured pixel x by default. Rounded grid assignments are a sensitivity analysis. The reported temperatures of the minima do not supply individual widths for other plotted observations. The stoichiometric lower contact has a possible one-sided discontinuity when a composition read shifts through x = 0.50.

The later nine upper symbols differ by at most 1.23 K from the corresponding SP Fig. 3 symbols archived as IDs 432–440. Together with the source history and repeated composition grid this supports grouping them as one source for validation. We retain all readings as a reproducibility check.

## A change in ranking and an ordering obstruction

All errors below are K on the digitized abscissae, with the compound retained and common pure references. Each entry gives RMS / peak / strict passes. The last row is included in the frozen benchmark. The other rows are external historical comparisons, excluded from the 391 denominator.

| Branch | Study 38 | Project SP |
|---|---|---|
| 1170 upper, 12 marks | 12.60 / 21.77 / 5 | 31.66 / 48.50 / 2 |
| 1170 lower, 12 marks | 16.81 / 22.56 / 2 | 9.94 / 14.60 / 6 |
| 2548 upper, 9 marks | 29.85 / 48.96 / 4 | 10.13 / 15.75 / 5 |
| 2548 lower, 11 marks | 6.87 / 10.91 / 8 | 3.56 / 6.25 / 11 |
| SP Fig. 3 upper, 9 marks | 29.44 / 48.63 / 3 | 8.78 / 15.53 / 6 |

For the later two tabulated invariant reactions, Study 38 predicts 749.36 and 756.21 K at 0.4343 and 0.4749 LiF. SP predicts 742.96 and 748.26 K at 0.4389 and 0.4693. Both get the order, lever signs and both temperatures within 10 K. Removing the compound shifts the respective eutectics to 726.85 and 724.68 K and eliminates the peritectic. It leaves all nine later upper points unchanged. Thus the evidence for including the compound comes mainly from reaction identity and lower arrests, while the liquid entropy difference affects the Li-rich upper branch.

**Test independent of the equation.** At fixed T and LiF mole fraction x, the liquid driving force for an arbitrary solid of composition y is

    D_y(x) = g(x) + (y−x) g'(x) − g_s(y)
    D_y'(x) = (y−x) g''(x).

Assume one convex liquid, with a connected region of complete melting above each final transition in this temperature interval. An intervening liquidus maximum higher than both neighbors needs a solid with composition between the two outer compositions. At an intermediate temperature the middle point has positive drive for at least one solid. If y is to the right, the right point has at least as large a drive. If y is to the left, the left point does. Both contradict complete melting at the endpoints. The argument allows arbitrary energies for all solids outside that interval, including solution compositions. It also follows using tangent inequalities without a second derivative. The tested solid set has y = 0, 0.5, 1.

| LiF x from marks | Source order | Upper T, K | Required peak, K | Floor with ±4 symbol / ±2 frame pixels | Floor with ±8 / ±2 |
|---|---|---|---|---|---|
| .5492 / .5994 / .6209 | later / later / early | 873.46 / 937.63 / 896.80 | ≥20.41 | ≥15.93 | ≥12.95 |
| .6209 / .6492 / .6719 | early / later / early | 896.80 / 979.29 / 950.22 | ≥14.53 | ≥10.05 | ≥7.07 |

The floor is half the difference between the middle lower temperature bound and the larger outer upper bound, conditional on strict x ordering. The script uses rational endpoints and independent pixel choices, also allowing independent shifts of the x and y calibration coordinates. These are reading scenarios. Any laboratory or composition uncertainty beyond those scenarios has to be evaluated separately. The first obstruction survives even ±10 symbol and ±2 frame pixels. At ±12 and ±2 it falls below 10 K. A solid with suitable Li fraction or different event interpretation could evade the test. No new solid is inferred.

The combined sources cannot be used as a consistent high-accuracy calibration panel under these assumptions. The conflict does not prove which source, purity, phase or event is responsible. Neither liquid passes the later upper panel. New evidence at x near 0.60–0.62 with paired onset and endset would distinguish them. Inspect [readings](results/archive_marks.csv), [scores](results/archive_scores.csv), [matched grid points](results/archive_pairs.csv), [contact identities](results/archive_contacts.csv) and [exact ordering bounds](results/archive_order.csv).
