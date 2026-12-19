# Why a small quantity of KF creates a difficult test

The [1951 report](ARCHIVE.md) calls ID 524 a minimum. Its nominal feed is NaF/KF/RbF = 0.21/0.05/0.74 and its temperature is 894.15 ±10 K in the later tabulation. Separate two cases. If this is **last melting**, the feed must already be liquid at 904.15 K to meet the raw target, provided the liquid persists upon further heating. If it is also a **congruent two-solid minimum**, complete freezing into NaF plus (K,Rb)F at the same temperature adds a chemical-potential equality. A congruent transition means that the phase amounts can reproduce the feed. The equalities below apply at the transition itself. An onset at another composition would need its own calculation.

## A solvent-normalized path

Use g relative to the pure liquids. All energies are molar per salt formula unit. Hold the parent fractions p = (21/95,74/95) fixed and add b moles KF per mole of parent. The liquid fractions in Na,K,Rb order are x = (p₁,b,p₂)/(1+b), z = xK and b = z/(1−z). Define

    D = [(1+b)gᴱ(x) − gᴱ(p)]/b
      = (1/b) ∫₀ᵇ μᴱK(v) dv.

Then exp[D/(RT)] is a geometric mean with respect to moles added. It is not the endpoint activity coefficient. With h(z) = z ln z + (1−z) ln(1−z),

    g(x) = (1−z)g(p) + RT h(z) + z D,
    p·μsolv(x) = g(p) + RT ln(1−z) + b[D−μᴱK(x)].

These follow independently from extensivity and the chemical-potential derivative. [Quadrature of the derivative and its curvature](results/insertion_check.csv) recovers both D and μᴱK−D. Let f be the vector of fusion free energies and g_d the energy of a solid assemblage of the same bulk composition. The necessary tests for an all-liquid state are

    D ≤ [g_d − (1−z)g(p) − RT h(z)] / z,
    μᴱK(x) − D ≥ [g(p) + p·fsolv + RT ln(1−z)] / b.

The first uses a dry competitor with mass balance. The second uses the two pure solvent solids independently. An additional solid phase cannot relax either inequality. If the full liquid Hessian is bounded above by M times ideal along the insertion path, then dμᴱK/db ≤ (M−1)RT/[b(1+b)]. Multiplication by b and integration gives μᴱK−D ≤ (M−1)RT ln(1+b)/b. The small KF fraction amplifies a modest molar Gibbs discrepancy into a large required partial response.

## Numerical implications at the favorable edge

At 904.15 K take the original K/Rb regular solid with W = 2500 J/mol. The dry competitor is 21% NaF and 79% solid solution with K fraction 5/79. Using the parent liquid of each indicated baseline gives the following [requirements](results/insertion.csv).

| kJ/mol unless dimensionless | Study 38 | SP |
|---|---:|---:|
| D upper limit | −20.46 | −22.28 |
| D calculated | −16.39 | +0.153 |
| Maximum geometric mean γK | 0.0657 | 0.0516 |
| Calculated geometric mean γK | 0.1131 | 1.0205 |
| Minimum endpoint minus mean | 11.80 | 13.61 |
| Calculated endpoint minus mean | 8.08 | 0.001 |
| Necessary maximum curvature ratio on p path | 2.61 | 2.86 |
| Dry energy excess, J/mol mix | 204 | 1122 |

Study 38's geometric mean is much closer than SP's. Its KF excess chemical potential is already very negative at insertion, approximately −33.28 kJ/mol at trace concentration. Yet the maximum sampled path ratio is only 2.29. For the proposed congruent transition the dry supporting plane sets μᴱK to −1.54 kJ/mol. With the Study 38 binary this requires a ratio of endpoint γK to its geometric mean of 12.39 at this T. The calculated ratio is 2.93. More attraction at all concentrations is insufficient.

An alternative parent composition y on the NaF–RbF edge gives g(y)−y·μ(x) ≤ M RT KL(y‖x) if the upper curvature bound holds along that chord. Replace μ by the upper bounds from pure solids. At yNa = 0.18308 this requires M ≥ 2.779 for the Study 38 binary. Using the proposed congruent tangent at yNa = 0.19169 raises the bound to 3.732. At 914.15 K the dry-energy test passes, but the model still drives precipitation of (K,Rb)F by about 968 J/mol. Adding the quoted uncertainty to the tolerance would also change the agreed scoring convention, so this last temperature is a sensitivity only.

Weakening the binary information matters. Assume the reported binary eutectic 507 gives equilibrium of the homogeneous liquid with both pure solids at T₀, binary curvature at least c times ideal there and mixing enthalpy at p above Hmin between T and T₀. The supporting-plane inequality and Gibbs–Helmholtz integration give

    g(p,T) ≥ −(T/T₀) p·f(T₀) + cRT KL(p‖x_eut) + (1−T/T₀)Hmin.

For T₀ = 930.15 K, Hmin = −1 kJ/mol and c = 0, only M ≥ 1.67 follows along the insertion path. For 940.15 K, Hmin = 0 and c = 0.2 the test gives 2.50. These are [hypothetical ranges](results/insertion_prior.csv), with no assigned probability.

## The missing direction

An independent derivative at fixed b yields

    ∂D/∂pNa = [(μNa−μRb)(x) − (μNa−μRb)(p)] / b.

At 904.15 K, if the nominal feed were a congruent minimum, the regular solid would require **+73.00 kJ/mol per unit parent sodium fraction** with the Study 38 binary. Study 38 gives **−9.37**. SP requires +71.99 and gives +1.08. T12_assign gives −4.76. The Study 39 solid alternative still requires +72.39 with the original binary. Between 884.15 and 904.15 K the three calculated regular-solid requirements at ten-degree steps are +69.03, +71.00 and +73.00. Each is conditional on transition at that T. [gradient.csv](results/gradient.csv) checks the identity against a five-point derivative.

At the favorable edge the Study 38 tangent would need Na, K and Rb shifts of +2.81, +6.77 and −1.53 kJ/mol, respectively. A term must preferentially affect **Rb-rich** neighborhoods and change rapidly on KF addition. A correction that lowers every partial potential together cannot reproduce this tangent. The inferred gradient is a target for discrimination, with no identification of molecular clusters. The [shell test](SHELLS.md) asks what an entire class of such models could accomplish.
