# Which eutectics can a liquid model possibly recover?

[ORNL-2548, §3.11](https://moltensalt.org/references/static/downloads/pdf/ORNL-2548.pdf#page=30) reports a **preliminary** NaF–KF–RbF eutectic at 21/5/74 mol% and 621 ± 10 °C. The question here is whether an arbitrary liquid Gibbs energy can put a three-solid eutectic there under the following assumptions.

1. The products are pure NaF, a K-rich (Na,K)F solid and one (K,Rb)F solid. The liquid composition is in their convex hull. The last condition is specific to a eutectic reaction with nonnegative product amounts.
2. As in the inherited solid model, the Na–K phase has ideal configurational mixing and an Na substitution penalty of 24,770 J/mol relative to the pure solid reference, up to 5 mol% Na. Both K-containing phases use the same pure KF reference.
3. The K–Rb phase is homogeneous and globally convex. Its dimensionless molar mixing free energy, after subtracting the linear pure-solid references, is

       g(v) = v ln v + (1−v) ln(1−v) + p(v),     p(0) = p(1) = 0.

   Here v is its Rb fraction. The excess polynomial p may have arbitrary temperature-dependent coefficients. The conclusion below depends on its degree, the ideal entropy and global convexity.

## Eliminate the liquid

Pure NaF fixes the Na fraction u of the K-rich phase through equality of Na chemical potentials. Conservation places an independent lower bound on v because only the K–Rb phase contains Rb and none of that phase contains Na. Finally, compare the KF chemical potential in both solids, relative to pure solid KF and divided by RT.

    u = exp[−24770/(RT)] < 0.05
    v ≥ b = x_Rb/(1−x_Na) = 0.93670886
    m(v) = g(v) − v g′(v) = ln(1−u).

At 894.15 K the required value is −0.0363819. No liquid activity is left in these equations. Along the K–Rb edge m′(v) = −v g″(v) ≤ 0. Thus it suffices to bound m(b) from above.

**Regular solution.** For p = Wv(1−v)/(RT), global convexity requires W ≤ 2RT. Consequently m(v) ≤ ln(1−v) + 2v², a decreasing function with derivative −(1−2v)²/(1−v). At b this gives −1.00516. Equality at b would require W = 23.08 kJ/mol where convexity allows at most 14.87. Inverting the inequality at fixed x_Na = 0.21 gives x_Rb ≤ 0.03049 at 894.15 K. This is a necessary bound **for this regular solid model**. The project previously used W = 2.50 kJ/mol. [Calculation](results/solid_limits.csv) and [composition stress](results/convex_exclusion.csv).

## Allow asymmetric interactions of arbitrary magnitude

Convexity requires −p″(z) ≤ 1/[z(1−z)] throughout the open interval. As p(0) = 0,

    m(b) = ln(1−b) + b² ∫₀¹ t [−p″(bt)] dt.

Choose the n-point Gaussian quadrature with positive weights wᵢ for measure t dt on [0,1]. If deg p ≤ 2n+1, the bracketed polynomial has degree ≤ 2n−1, so quadrature integrates it exactly. Apply the curvature inequality at each node tᵢ to get

    m(v) ≤ m(b) ≤ ln(1−b) + b Σᵢ wᵢ / [tᵢ (1−b tᵢ)].

The rational function on the right is evaluated at the nodes only. There is no assumption of exact Gaussian integration of its singularity. A Redlich–Kister excess of the form v(1−v) Σⱼ Lⱼ(2v−1)ʲ reaches degree at most j_max + 2.

| Composition stress in each of Na and Rb | Temperature stress | Excess degree through | Highest RK index | Upper bound on m | Lower bound required |
|---|---:|---:|---:|---:|---:|
| Printed composition | ±10 K | 11 | 9 | −0.038225 | −0.037783 |
| ±2 percentage points | ±20 K | 9 | 7 | −0.041365 | −0.039198 |
| ±5 percentage points | ±20 K | 7 | 5 | −0.055793 | −0.039198 |

Each upper bound lies strictly below the required minimum. The first margin is small. The latter two rows are sensitivity scenarios, with no claim of measured composition uncertainty. The most permissive b uses both fractions reduced. The smallest required value uses the highest T. The inequalities use unrounded values in [the table](results/convex_polynomial.csv). A zero in the excluded column means the inequality was inconclusive.

### Arithmetic check

[convex.py](convex.py) uses only rational arithmetic for the comparisons, taking R as the value in the project. It constructs an orthogonal polynomial P of degree n by the shifted Jacobi formula and checks its first n weighted moments vanish. Its roots are interior and distinct by orthogonality. Dividing by P and integrating the remainder yields exactness through degree 2n−1. Each weight equals the integral of the square of the corresponding Lagrange basis polynomial, hence is positive. At the roots of P one can replace the singular factor by the polynomial

    (1−P(t)/P(0))/t + b (1−P(t)/P(1/b))/(1−bt).

This interpolant integrates by rational moments. The code also checks agreement with independently computed SciPy Jacobi nodes and weights to 1e−12. Truncating ln(1−b) at 240 negative terms gives an upper bound. For y = 24770/(RT), the reciprocal of the exponential series through degree 25 bounds u above by U. Then ln(1−u) ≥ −U − U²/[2(1−U)]. These one-sided bounds preserve the exclusion.

## What could overturn the conclusion?

The test rules out a specific reaction under a class of solid models. It says nothing by itself about the minimum error for a fixed-composition liquidus crossing. It leaves open a different phase assemblage, Na solubility in the Rb-rich solid, different Na–K thermodynamics, a miscibility gap, or an arrest assigned to another transition. A nonconvex free energy requires a common-tangent check and comparison against every competitor. A mathematical fit of an unstable branch would be spurious.

The discriminating observation would be the number, identity and composition of solids coexisting near the reported arrest. In particular, measure Na in the Rb-rich phase and K partition across solids. Revisit the ternary liquid only after specifying a feasible reaction. Keep the original temperature in the prediction ledger throughout.
