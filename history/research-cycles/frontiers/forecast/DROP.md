# How much shape information is in three calorimetric drops?

[Reduced heat](heats.py) · [Shared transfers](drops.py) · [Reference cancellation](dropcontrast.py) · [Curvature transport](triangles.py) · [Joint inference](JOINT.md) · [Heat-capacity test](CYCLE.md)

Use the [2024 drop study](https://doi.org/10.1063/5.0144910), [Tables III and IV and sample preparation](https://www.researchgate.net/publication/377491444_A_new_methodology_for_measuring_the_enthalpies_of_mixing_and_heat_capacities_of_molten_chloride_salts_using_high_temperature_drop_calorimetry). The center mixture was ball-milled and the other two hand-milled. The paper's error criterion uses two standard deviations of the mean. Treat the printed ± as deterministic widths for sensitivity throughout. Neither independent errors nor full systematic uncertainty are established. Values transcribed into the code use LiCl fraction x.

| x | Room and hot T, K | Transfer, J/g | Derived mixing, J/mol | Rebuilt using central pure drops, J/mol |
|---|---|---:|---:|---:|
| .250/.999 | 297.62 → 1070.41 | 1059.07 ±1.90 | −2830 ±130 | −2871 |
| .595 | 297.73 → 1070.51 | 1216.56 ±2.71 | −3520 ±150 | −3518 |
| .749 | 297.48 → 1070.39 | 1324.74 ±.92 | −3040 ±50 | −3030 |

The first table row by increasing x has a .999 mole sum. The text indicates .251 for LiCl. Normalize the printed pair and repeat with .251. Use the table's −3520 rather than the prose's −3530. The pure KCl and LiCl drops used here are 75.03 ±1.63 and 68.16 ±1.77 kJ/mol. In the rebuild use molar masses 74.551 and 42.394, correct to 298.15 and 1070.51 K with solid capacities 51.287 and 48.028, hot liquid capacities 73.597 and 63.245 in J/(mol K). The correction is approximate. Excess Cp within ±10 would shift the chord contrast defined below by at most 21.44 J/mol through the hot alignment alone.

## If the derived widths are used literally

Let H(x) vanish at both pure liquids. If H is cubic or lower then H/[x(1−x)] must be affine. The middle value minus its chord exceeds zero by 1227.33 J/mol. The maximum reduction from all three printed widths is 1020.25. The remaining 207.08 rules out the subregular as well as the regular form under these assumptions. The obstruction disappears with 1.203 times the widths, ±21.87 J/mol extra independent errors, a suitable common shift of 176.60 J/mol, or coordinated mole fraction errors of about .00430 with H fixed. The last test is for the derived values only. Explaining it through the 0.12 K spread alone needs at least 341 J/(mol K) of excess heat-capacity magnitude.

For a shape test independent of polynomial order, write

    H(x) = a x(x−1)/2 + ∫₀¹ [(x−t)₊² − x(1−t)²] v(t) dt/2,     v=H‴.

Take a linear combination of the three observations cancelling the first term. Divide its distance from zero by an upper bound on the absolute integral of its combined kernel. Optimize the direction by also imposing a zero of that kernel at a candidate switch. The [rational check](heats.py) constructs the opposite bound with H″=a₀+L|x−m| and checks all bands directly. At full widths the least L lies within 0.00001 J/mol of **32669.82684 J/mol**, m≈.351897. The maximizing curvature sign change is in H‴, with H″ positive throughout this example. Half widths require 72.168 kJ/mol. Using x=.251 yields 32.341 at full widths. See [results](../results/forecast/heat_shape.csv). All assume a common-temperature H.

## Shared pure references change the inference

Write the drop vector as Y = Bp + H with rows Bᵢ=(1−xᵢ,xᵢ). Reusing a pair of pure measurements p induces covariance even when all raw drops are independent. The illustrative covariance is diag(u²)+B diag(u_p²) Bᵀ. It gives about .96 correlation between the center and Li-rich mixing estimates. Their quadratic errors are 1252 and 1388 J/mol. The reported derived widths are much closer to those from mass conversion of mixture measurements alone. A shared calibration could also cancel some uncertainties. Resolving this requires the original reduction and covariance.

| Heat family | Minimum multiple of derived widths | Of raw widths with fixed pure drops | Of all raw widths with two shared pure values |
|---|---:|---:|---:|
| Zero | 60.80 | 65.26 | 2.43 |
| SP Eq. 44 | 6.32 | 7.03 | 1.84 |
| −15200 x(1−x) | 3.65 | 3.71 | 1.22 |
| Any regular | 1.76 | 1.74 | .471 |
| Any subregular | 1.20 | 1.26 | .420 |

These are feasibility radii of linear spaces, with no estimated coefficients transferred into any liquid model. The [JANAF LiCl](https://janaf.nist.gov/tables/Cl-042.html) and [KCl](https://janaf.nist.gov/tables/Cl-037.html) transfers near 1070.51 K are about 64.18 and 71.74 kJ/mol, respectively, versus 68.14 and 75.00 after the pure-drop alignment. Replacing the pure references independently can even reverse the sign of the inferred individual heats. See [raw reconstruction](../results/forecast/raw.csv) and [family table](../results/forecast/raw_families.csv).

## A curvature measurement independent of both pure transfers

For a<b<c the three feeds and λ=(b−a)/(c−a), define

    W = [Y(b)−(1−λ)Y(a)−λY(c)] / [(b−a)(c−b)] = −H[a,b,c].

The affine references disappear. A common multiplicative instrument gain, differences in initial solid enthalpy and temperature-dependent alignment errors can still matter. This gives −10117.94 ±4168.08 J/mol by interval addition. For a regular solution this is its coefficient. More generally W measures −½ of a triangularly weighted mean of H″. The nominal chord remains negative even with the raw mixture widths. The lower extreme reaches −15200 under ±.000692 composition error, and the upper extreme reaches zero near ±.0048665.

In [the assay calculation](dropcontrast.py), the molar mass and both alignment corrections move with x. For fixed readings, moving a node changes W by its Lagrange weight times the difference of the data slope and the derivative of the quadratic interpolant at that node. The difference is negative throughout the .005 box at both extreme reading choices, verified by intervals. Thus two opposite corners suffice. At .251 the nominal W range is [−14200,−5844] J/mol with outward rounding. Results in [drop_assay.csv](../results/forecast/drop_assay.csv) supersede the less precise interval enclosure in raw_stress.csv.

## Convert that curvature to a fusion restriction

Write P for the triangular distribution with knots a,b,c and Q for knots 0,y,1. The [divided difference identity](https://stat.cmu.edu/~ryantibs/papers/dspline.pdf#page=67) applied twice gives

    |H(y)/[y(1−y)] − W| ≤ ½ ‖H‴‖∞ W₁(P,Q).

Integrate by parts against the two CDFs. The absolute CDF integral is the [one-dimensional transport distance](https://people.csail.mit.edu/jsolomon/assets/thesis.compressed.pdf#page=19). Equality for the difference alone follows by choosing H‴ proportional to the sign of the CDF difference. The free quadratic mode then matches W. Knot motion by Δ changes this distance by at most Δ when moving all three knots, or Δ/3 for one knot, using the same uniform simplex weights on the knots. Piecewise quadratic absolute integrals and outward bounds over entire y cells give [the table](../results/forecast/triangles.csv).

For pure terminal crystals, constant mixing enthalpy, the project fusion functions and T near the invariant (take 620 K as a lower bound with increasing fusion enthalpies), impose ‖H‴‖∞≤100 kJ/mol. The fusion lower limit over **any** y is 14.82 kJ/mol nominally. It drops to about 13.08 with ±.005 assay on all three drops. With exact feeds, reconciling 13.227 kJ/mol without thermal change needs at least about 247 kJ/mol of third derivative magnitude. This is a sensitivity result. The 100 kJ/mol ceiling is a modeling assumption, and composition uncertainty can determine which conclusion survives.
