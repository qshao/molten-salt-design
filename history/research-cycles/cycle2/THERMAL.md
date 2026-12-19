# A lower bound on the thermal response required by the two RbF feeds

The [two-minimum test](TROUGHS.md) is exact at zero melting range. We now allow finite melting ranges and ask a weaker question. This calculation uses the nominal reported mole fractions. A is ID 517 and B is ID 523 throughout this note.

## Which readings would imply the bound?

Require just two statements.

1. Both A and B are wholly liquid by H = 724.15 K. This follows from the strict 10 K goal for both upper endpoints.
2. B is fully dry at L = 703.15 K. This follows if its first melting must also be within the goal. We test an alternative requiring A dry at 704.15 K separately.

The second implication **requires a first-melting constraint**. It is unjustified if both records refer only to final melting. The lower and upper endpoints could be very far apart. The [archival qualification](ARCHIVE.md) is essential. We also test adding 10 K to B's temperature tolerance as a separate width sensitivity. The primary target stays fixed.

## Construction

Use F for the homogeneous liquid Gibbs energy per mole of constituent salts relative to pure solids at the same T. Let M(x,T) be the Gibbs energy of the feasible mixture of pure LiF and K/Rb solid solution in this reference. Denote by P_B(x,T) its tangent plane at B, evaluated at x. At L, pure LiF and K/Rb of the specified composition support every available crystal. The numerical code checks the LiRbF₂ margin and both pure limits. The convexity of the K/Rb solid in this interval is needed. These two phases with positive amounts reproduce B, so any trial liquid at x must have

    D(L) = F(x,L) − P_B(x,L) ≥ 0.

This follows from adding an infinitesimal amount of liquid to the solid assemblage and changing its amounts and K/Rb ratio to conserve mass. It holds even when x lies outside the two-phase tie line at B. The dry energy is differentiable in this region.

Write x(r)=B+r(A−B). Choose r=1/3 and x=x(r), giving .433333/.296667/.27 Li/K/Rb. Define z=x(1+u), v=x(−4), p=(4+r)/(5+u). Then pz+(1−p)v=x. Use u=2.25 for the regular crystal or 1.8 for the collective one. These are convenient test directions chosen after exploring the inequalities. They are held fixed in both liquid calculations. They are test compositions, with no change to a model parameter. Both z and v are feasible solid assemblages, with v entirely K/Rb. At H the liquid tangents τ at A and B must obey

    W = p[τ_A(z)−M(z,H)] + (1−p)[τ_B(v)−M(v,H)] ≤ 0.

Define the liquid and solid energy differences

    J = p τ_A(z) + (1−p) τ_B(v) − F(x,H)
    C = p M(z,H) + (1−p) M(v,H) − P_B(x,H).

Then W=D(H)+J−C, so the required decrease D(L)−D(H) must be at least J−C. These differences cancel pure reference shifts at H. For a function f(r)=F(x(r),H), the weight in J on its second derivative is

    K(s) = p(1+u−s) − max(r−s,0),     0 ≤ s ≤ 1.

This follows by integrating f twice from s=0. The extrapolated tangents cancel both the constant and linear part, even with different intercepts and slopes at each T. The kernel is positive. Its integral c = [p(1+2u)−r²]/2 gives J/(RTc) as a **weighted mean directional curvature**, with R evaluated in J/mol/K and T=H. The direction is A−B in mole fractions. Large positive liquid curvature makes the upper crossings harder to reconcile with a nearby dry state.

Gibbs–Helmholtz gives a second form. Define the effective enthalpy as the enthalpy of a trial liquid at x minus the supporting-plane enthalpy extrapolated from B at fixed solid composition. Its average in reciprocal temperature is

    H_eff = [H D(L) − L D(H)]/(H−L) ≥ L(J−C)/(H−L).

The ordinary temperature average of the conjugate entropy must satisfy S_eff ≥ (J−C)/(H−L). These are formal, possibly metastable thermodynamic continuations. Neither quantity is an observed calorimetric peak or a heat of fusion at the feed.

## Results at the locked tolerance

Use B dry at 703.15 K. Quantities in J/mol except enthalpy in kJ/mol. Both alternatives use the same pure salt standards. Liquid curvature is normalized by RT. In the last column a positive value is the minimum fractional reduction of J if the liquid enthalpy is held fixed.

| Liquid and K/Rb crystal | J | C | Mean curvature | Required H_eff | Actual H_eff | Minimum decrease of J |
|---|---:|---:|---:|---:|---:|---:|
| Study 38 regular | 1089.32 | 286.58 | .11392 | 26.88 | 15.70 | 30.7% |
| Study 38 collective | 967.10 | 390.10 | .11391 | 19.32 | 17.79 | 4.7% |
| SP regular | 1070.69 | 286.58 | .11197 | 26.25 | 18.71 | 21.1% |
| SP collective | 950.54 | 390.10 | .11196 | 18.77 | 20.80 | no exclusion |

The necessary condition for a general added liquid term under the original solids is particularly useful. Define δH as its average enthalpy at the trial composition in reciprocal temperature, in J/mol, and δJ as its change to the weighted liquid curvature **in energy units**. For the Study 38 regular case,

    −δJ + (21/703.15) δH ≥ 333.91 J/mol.

Under the collective crystal it becomes ≥45.65 J/mol, with a different curvature kernel. Thus even a +2 kJ/mol enthalpy change still requires a 25.2% reduction of J in the regular case. A pure entropy adjustment must soften the curvature, and could in principle do so. A purely affine entropy correction anywhere on this composition segment cannot do it. If the candidate replaces solid energies, recompute C and the thermal plane. Under SP + collective the inequality has slack, which gives no positive evidence that those phases explain the observations.

| Study 38, B dry | Required entropy / actual, J/(mol K) | Band still excluded with unchanged J and unchanged effective entropy | Band still excluded with unchanged J and unchanged effective enthalpy |
|---|---:|---:|---:|
| Regular | 38.23 / 23.15 | 16.76 K | 17.22 K |
| Collective | 27.48 / 25.06 | 11.01 K | 10.89 K |

These are endpoint tests evaluated at each indicated band. For an affine-in-composition temperature-independent energy correction, J and S_eff are unchanged. For an affine-in-composition correction proportional to T, J and H_eff are unchanged. General terms can change both. At least one of the three tested endpoints exceeds the indicated band in the corresponding fixed class. This is not a universal lower bound on the separation of melting temperatures of any one feed.

**Uncertainty.** With B allowed an additional 10 K, H=734.15 K and B dry at 693.15 K, neither Study 38 crystal case is excluded by the same test. If A is instead required dry at 704.15 K, the regular case retains positive energy and enthalpy inequalities of 90.77 and 116.19 J/mol, while the collective case remains inconclusive. A has no reported width here. This principal limitation and the unknown event assignments preclude claiming that new liquid mechanisms are impossible.

## How this differs from the earlier exclusions

The two-term and quartic certificates use the algebraic form of a candidate. Their lower bounds can be much larger for the restricted classes. The present inequality accepts **any differentiable correction** and quantifies a trade between an integral of its composition curvature and its caloric effect. It suggests two inexpensive filters before global evaluation. Compute the tangent differences directly and check the energy budget. Check whether any necessary reduction creates a liquid instability elsewhere. An inequality pass alone is insufficient to predict a reaction.

[Interval equations](interval41.py) · [Thermal test](strip.py) · [Output](results/thermal_strip.csv) · [Trade table](results/strip_trade.csv) · [Band tests](results/strip_thresholds.csv). The independent scalar calculation agreed with the archived partial energies to better than 10⁻⁷ J/mol over 350 random projections. Arithmetic is enclosed with mpmath intervals at 42 decimal digits. This checks nominal archived coefficients and trial inequalities. It says nothing about the experimental distribution of those coefficients.
