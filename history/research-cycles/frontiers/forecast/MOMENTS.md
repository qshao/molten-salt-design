# Bounded curvature variation without a grid

[Implementation](moments.py) · [Recovery](verify_moments.py) · [Refinement](sharpen.py) · [Reference checks](BASIN.md)

Given arbitrary finite observations of a binary liquid at the same temperature, is there a single excess function matching every chemical-potential interval with an absolutely continuous curvature k and |k′|≤L? After a specified thermal continuation, the same question applies to the temperature-independent residual. A discretization that fixes finitely many trial slopes can falsely reject a compatible liquid. Here the continuum feasibility problem for the contact rows has an exact finite second-order cone representation.

## Moment identity

On a gap of length h normalize distance to t∈[0,1]. Set v(t)=k′(x+ht), where the derivative is per unit mole fraction. Write v=2a−L with 0≤a≤L. Denote the first three unnormalized moments of a by A,B,C. For L>0 the following conditions are necessary and sufficient for such a density. For **each** of the two triples

    (A,B,C),   (L−A, L/2−B, L/3−C)

require A≥0, C≥0 and AC ≥ B²+A⁴/(12L²), using that triple's entries. Represent this by some w≥0 with wL≥A², AC≥B²+w²/12. Both inequalities are rotated cones. When L=0 use both cone sets directly. They enforce zero density.

**Necessity.** Among all densities ≤L of mass A and centroid B/A, the centered interval of length A/L at density L has smallest variance, even on the real line. To see this, subtract the interval density and integrate against squared distance from its center minus the squared radius. The integrand is nonnegative on both parts. Apply the same argument to the complement.

**Sufficiency.** For 0<A<L divide the inequalities by their masses and add. Rearrangement gives A²/(2L)≤B≤A−A²/(2L), exactly the requirement that both centered intervals lie in [0,1]. Use the filled interval for the least C and the complement of the complementary interval for the largest C. A convex combination realizes any intervening C without exceeding L. At A=0 the first cone forces B=0 and the other forces C≤0, hence C=0. At A=L apply symmetry. This is a short bounded-density moment argument related to the [classical Markov problem](https://arxiv.org/pdf/0805.0049#page=54). No mathematical priority claim is intended.

## Exact propagation

Let u=2A−L, v₁=2B−L/2, v₂=2C−L/3. Define M=k(x)+h(u−v₁), N=k(x)/2+h(u−v₂)/2. They are the normalized integrals of k and tk. With s the crystal composition, A_s=f+(s−x)f′ and k=f″,

    k(x+h) = k(x)+hu,
    A_s(x+h) = A_s(x)+h[(s−x)M−hN].

Carry the two partials s=0 and 1, enforcing A₀(0)=A₁(1)=0. The scalar f=(1−x)A₀+xA₁ has f′=A₁−A₀, f″=k, and both pure limits. This yields exact feasibility for any finite collection of linear inequalities on values, partials and endpoint curvatures. The interval construction recovers k as a continuous piecewise linear function, f twice continuously differentiable. Separate thermal fields need their own moments. Global strict stability, the existence of a phase sequence and absence of competing unmodeled solids require additional tests. They do not follow from the moment constraints alone.

## Numerical validation and proof standards

- [1,000 deterministic density checks](../results/forecast/arcs.csv), both extreme second moments at five masses including zero and full, and incompatible extensions beyond them.
- [531 earlier contact cases](../results/forecast/replicated.csv) from the [binary study](../binary/SMOOTH.md), with its own terminal assumptions and definition of total excess curvature. Recovered switching points supply intervals for a second, linear optimization. Added roots of the combined dual kernel when useful. Reintegrated the actual piecewise solution, clipping roundoff in saturated slopes before the final residual test.
- In [the refined table](../results/forecast/refined.csv) all 531 have independent numerical lower and upper estimates with absolute difference below .000253, normalized difference below 1.39×10⁻⁷ using max(1,L), and largest constraint violation below 1.35×10⁻⁹. Solver objective values on their own are less reliable, especially at a very large L.
- The [Basin](BASIN.md), [joint](JOINT.md), [three-drop](DROP.md) and [ideal-group](EMF.md) tests use additional rational or interval verifiers. These have stronger status than the general scan. The continuum theorem concerns the mathematical cones. Floating-point solution of those cones by itself is never a proof of a narrow experimental exclusion.
