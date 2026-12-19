# How much of a discrepancy survives reading the plot?

In [Lipkina et al., Fig. 6](https://ars.els-cdn.com/content/image/1-s2.0-S0022311522003877-gr6_lrg.jpg) the authors' circle and a historical square differ by one pixel horizontally and 123 vertically near 40 mol% NaF. The x axis is CsF. Id 57 is the circle at (1355,704), .400268 NaF and 1037.14 K. Id 69 is the square at (1356,827), .399732 NaF and 989.90 K. The legend identifies the historical source as [Deadmore and Machin](https://doi.org/10.1021/j100835a502). The [1987 diagram](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=10) for NaF–CsF uses that same study. Its marker 78 at .402834 and 998.89 K may be a different reading of the same datum. These are not three independent measurements. The numerical 1960 primary table was unavailable. [Image hash and event context](../../../mathematical-thermodynamics/overlap36/sources.md) · [Axes](../../../mathematical-thermodynamics/overlap36/inputs/graph.csv) · [Pixels](../../../mathematical-thermodynamics/overlap36/inputs/markers.csv). This discrepancy was visible in [Study 34](../../../mathematical-thermodynamics/hierarchical_response/README.md).

## Single comparison, arbitrary solid

Use just 57 and 69 as equilibrium **final** melting events. Write y for the higher marker's NaF fraction, x for the lower one's, w for the NaF fraction in a winning solid and M for the ceiling of total curvature relative to ideal. For x<y the dimensionless liquid gain on that solid is bounded by M times

    S(x,y,w) = ∫ from x to y of max(0,w−t) / [t(1−t)] dt.

This is zero if w≤x, the binary relative entropy D(w‖x) if x<w<y and w log(y/x)+(1−w)log[(1−y)/(1−x)] if w≥y. Reflect both species if y<x. The maximum over all w is the larger of the two component log ratios. The formula follows from Gibbs–Duhem and 0≤g″≤M/[t(1−t)]. For a collection of feeds below y the minimum of positive weighted bounds increases in w. Above y it decreases. The maximum over w of their pointwise minimum occurs at an endpoint or where these envelopes meet. If both sides constrain w, a common binary curvature profile at a single comparison temperature can saturate the separate positive-part integrals by using M times the ideal curvature between w and the outer cold feeds on the gain side, zero where the integrand is negative. In general, when cold feeds on opposite sides of y are compared, use M wherever the signed integral gains on that side and zero elsewhere. No prescribed boundary derivative or temperature continuation follows.

Use A equal to the square's reported temperature plus 10 and B the circle's minus 10. Suppose transfer heat into the liquid at x from that crystal is at least h on average over [A,B] with inverse temperature weighting. A necessary condition is

    h/M < R max(log(y/x), log[(1−y)/(1−x)]) / (1/A−1/B).

The ceiling for h/M is .421 kJ/mol rounded up. Including the SP position independently would imply .00121, at a crystal composition of .40172, illustrating how duplicated graphic evidence can give false precision. Keeping the SP reading and dropping the square gives .199 using id 58 as an additional support. Removing both historical series gives 29.92. [Source omissions](../results/solids/nc_omit.csv) · [Parent scale](../results/solids/nc_control.csv).

## Actual heat at the hotter liquidus

A second calculation dispenses with the average heat at x. If the last crystal at y melts at T, its dimensionless drive there vanishes. At a comparison temperature C with A≤C<T, x is fully molten. Thus the drive at y,C is bounded above by M S, with S maximized over the unknown crystal. A finite transfer heat-capacity ceiling L at y implies H(y,u) ≥ H(y,T)−L(T−u) over C≤u≤T. Downward jumps of transfer heat on heating are allowed. They correspond to an increase of the reference solid's enthalpy on heating. Assume the relevant solid hull continues over this range, and use a uniform M at the selected comparison temperatures. Integrating Gibbs–Helmholtz gives

    H(y,T) ≤ [R M S + L (T/C − 1 − log(T/C))] / (1/C−1/T).

This L bounds the **partial liquid transfer** heat capacity for the unknown crystal. In [the other temperature proof](WINDOW.md) K bounds **pure reference minus solid** capacities. Do not identify the two ceilings.

For L>0 put u=T/C−1. The optimal u solves log(1+u)−u/(1+u)=RMS/L capped at T/A−1. At a fixed C=A the bound is a convex numerator divided by a positive affine denominator in 1/T, so its maximum on an interval is at an endpoint. On the unconstrained part the minimum is proportional to T. They meet with equal slope, and the unconstrained part increases. The maximum of the optimized bound is therefore also at an endpoint. With several available feed sets one can subdivide the T interval and take the minimum of these individual upper bounds on each part. [Code and checks](isotherm.py) · [Subset calculations in J/mol](../results/solids/isotherm.csv).

## Uncertainty

Allow the two points independent offsets and give both the same shifted horizontal and vertical calibrations. Test a deliberately looser independent-axis calculation separately. For common calibration and zero assay stress the composition ratio extrema occur at box corners by cancellation of the axis span. With assay errors the numerator and denominator after multiplying through by the span are affine, so the same is true. For fixed rows the minimum of 1/A−1/B is at an endpoint of each axis shift. For the top tick, the derivative of 1/T is −(T−T_low)/(span T²). The function (T−T_low)/T² increases for T<2T_low, as on these ranges. The cooler reading has a larger effective T_low after shifts. Thus for A<B the top tick derivative of 1/A−1/B is positive. The bottom tick derivative is negative from −(T_high−T)/(span T²), since the cooler reading has higher effective T_high. A≤B is checked at the limiting marker shifts. If they overlap there is no positive gap to use. Composition and temperature offsets are independent. No conversion into confidence levels is possible.

| Stress on Fig. 6 | Max h/M in kJ/mol | Max H at the actual hotter contact, kJ/mol |
|---|---:|---:|
| Nominal | 0.421 | 2.196 |
| ±2 marker and ±2 axis px | 2.246 | 5.968 |
| Same with ±.001 assay per feed | 3.922 | 9.512 |
| Same with ±.005 assay per feed | 10.624 | 23.689 |
| ±2 px and ±5 K additional shifts, no assay change | 3.690 | 8.817 |

Last column uses M=2, L=100 J/mol/K, hypothetical input scales. Use only the two symbols. Values are rounded up at the displayed precision. [Pixel calculation](pixels.py) · [Average heat](../results/solids/nc_stress.csv) · [Actual heat in J/mol](../results/solids/isotherm_nc.csv). The controls give ordinary terminal heat scales around 21–31 kJ/mol. The contrast merits an assay and event check before making a very sharp new liquid term. An additional ±.005 concentration displacement substantially changes the result.
