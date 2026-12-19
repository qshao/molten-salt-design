# From equal-size groups to size mixtures

For an ideal mixture of distinct associates the equilibrium normalization generalizes to

    Σ a_N exp(N·p)=1,    Σ(N−m x) a_N exp(N·p)=0,    m=ΣNᵢ.

Here m ranges from 1 to a cap n, and P_N=a_N exp(N·p) are *group* probabilities. This follows by minimizing Σ n_N [log(n_N/Σ n_M)−log a_N] with the mass constraints Σ N n_N fixed. The pure standards imply Σ_{N=m eᵢ} a_N=1 for each species. The first moment at x is x times the mean size, which can vary with the field. Each group is neutral. There is no assumption of a common degeneracy or internal energy. This class still excludes interactions between groups.

For a target requiring z_k>d>0, with z=p(y)−p(x), let a=z_k−x·z, v=(z−(x·z)1)/a. Thus a>d and x·v=0, v_k=1. For each s define the scalar c(s) by

    Σ P_N exp[s N·v−m c(s)]=1.

The derivative c′(s) is the mean N·v divided by mean m under those weights. Its derivative is the weighted mean of (N·v−m c′)² divided by mean m, hence nonnegative. This accounts for the changing mean size. We have c(0)=c′(0)=0 and c′(a)=y·v. Therefore y·v≥0 and c′(d)≤y·v. Define t_N=d(N−m y)·v and B=d y·v≥0. Then 0≤b=B−c(d)≤B, and the necessary constraint is

    Σ P_N t_N exp[t_N−(n−m)b] ≤ 0.

Indeed, evaluate c′(d)≤y·v and multiply by the common positive exp(−n b). This use of monotonicity avoids treating the unknown normalization as independent of size. A lower bound on a positive term uses b=B, on a negative term b=0. For n=m this reduces to the previous one-dimensional test. A strictly positive lower bound on the entire sum excludes all possible internal weights.

## Linking a measured binary eutectic

At a fixed temperature use an additional binary with prescribed potentials p_B and composition x_B. For each count supported on that edge define V_N=exp[N·(p_B−p)] and otherwise zero. Then

    Σ P_N V_N = 1,    Σ P_N V_N(Nᵢ−m x_Bᵢ)=0.

This supplies two linear constraints without specifying the rest of the binary surface. If p_B comes from a two-solid coexistence at a different temperature, specify the partial thermal continuation, the composition convention and the solid solutions. For one pure i and one host j substituting i up to fraction u_max with penalty H, put u=min(u_max,exp(−H/RT)). At coexistence rᵢ=0 and

    rⱼ=log(1−u)+u[log u + H/(RT)]/(1−u),   r=p_B+d_fusion.

Verify the uncapped maximizer or the one-sided sign at the cap, and x_Bᵢ between u and one. For two pure solids use both rᵢ=rⱼ=0. With a rectangular interval for V_N introduce unknown q_N=P_N V_N, constrained between the two endpoint multiples of P_N. These relaxations favor the liquid. They do not assert the measurements have those widths.

## Four-temperature tests

The ternary feed x is record 15, y is 751. Use the two reported binary eutectics 3 and 5 (NaF 0.40 at 983.15 K in NaF–KF and KF 0.43 at 898.15 K in KF–CsF). These are compiled [Janz entries 4665 and 3959](../../../mathematical-thermodynamics/overlap36/inputs/phases.csv). Their primary events and experimental widths are unresolved. We assume coexistence in the liquid with pure NaF plus a K-rich solution, and pure KF plus a Cs-rich solution respectively. The [source record](../../cycle1/results/event_map.csv) is unchanged. See also [Sangster and Pelton, Figs. 5 and 9](https://srd.nist.gov/jpcrdreprint/1.555803.pdf) and [Dixon et al., §4.2.3 and Tables 4–5](https://doi.org/10.1016/j.molliq.2024.125056) for alternatives. None of those are direct observations of an associate size.

Use 851.2 K as the common comparison temperature. Only the assumed groups at this temperature enter the proof. The thermal change of each liquid partial mixing potential to a given temperature involves the integral of the corresponding partial mixing enthalpy against d(1/T)/R. An upper bound on p(x) and on the thermal change at y gives three positive constants d_k such that a nonnegative drive at U=937.671568627451 K requires z_k>d_k for at least one k. The test checks the upper drives at all three thresholds jointly. The directions require the bounds

    (y·p)/yᵢ − pᵢ ≤ zᵢ ≤ −pᵢ

from the pure supports as in [the equal-size case](ASSOCIATES.md). These inequalities apply by convexity, independent of which group sizes are present. For i,j other than k set h=vᵢ−vⱼ=(zᵢ−zⱼ)/a. With vₖ=1 and x·v=0, t_N and B are affine in h. Cover the bounded h range and verify the comparison against every count, using the smallest value of t exp(t) and the worst allowable sign-dependent attenuation. The probabilities sum to one, so the largest positive coefficient residual is a rigorous correction to a linear dual sum. See [mixed.py](mixed.py) and [checked cells](../results/mixed_checks.csv). The relaxations use a box over the potentials on each face. They allow the correlations between counts to be more favorable than physical constraints may permit.

### Limits with fixed thermal changes

[Nominal, thermal and temperature cases](../results/mixed_summary.csv). All temperatures in the last two rows may move through the required windows. The upper comparison already permits the most favorable 10 K change of marker 751 in every row. The first three rows impose 851.2 K exactly for x.

| Other constraints | Largest excluded cap on m |
|---|---:|
| Pure references alone | 4 |
| Add the nominal KF–CsF binary | 7 |
| Add both nominal binaries | 13 |
| Both binary eutectics free within 10 K, fixed ternary invariant | 11 |
| Both binary eutectics and ternary invariant free within 10 K | 10 |
| Same and a further ±5 kJ/mol stress on the partial enthalpies at y only | 8 |

The first five rows retain the Study 38 liquid thermal changes at the needed feeds. The two nominal binaries plus the two ternary feeds impose a joint constraint. Letting both binary temperatures vary independently does not require the entire binary surface at any temperature. For the fifth row the 285 different count vectors include all singletons, pairs and larger groups through ten formula units. The largest excluded cap is a lower bound on the complexity of this specific model class, not a count of fitted parameters.

### Limits without the Study 38 liquid

Keep the prescribed solid and pure fusion functions and the nominal mole fractions. Replace the detailed mixing enthalpy functions by |partial Hmix|≤B independently for every component at each needed composition from 851.2 K to its comparison temperature. Bounding its weighted mean is sufficient. The invariant can move by ±10 K, the two binary temperatures can move by ±10 K, and the upper comparison uses marker 751 minus 10 K. Test every allowable solid composition. The common-temperature fields and all group probabilities remain unspecified within the necessary constraints. [Finite certificates](../results/enthalpy_proof.json) and [checks](../results/enthalpy_checked.csv) can be replayed with heat_verify.py --verify.

| B in kJ/mol | Largest excluded cap checked | Counts |
|---:|---:|---:|
| 0 | 9 | 219 |
| 2 | 8 | 164 |
| 5 | 6 | 83 |
| 8 | 5 | 55 |
| 10 | 5 | 55 |

These are separate hypotheses, not uncertainty intervals inferred from experiment. A useful contrapositive at nominal compositions is that a successful ideal size mixture restricted to six formula units requires at least one of these weighted partial mixing enthalpies to exceed 5 kJ/mol in absolute value, a different phase assignment, or another change to the stated hypotheses. The project does not supply measurements of every required partial quantity. Even the 10 kJ/mol case retains the cap, pure standards and solid equations. Nonideal coupling between associates, changes in the solids, and changing the liquid-event interpretation can evade the proof. The method concerns constraints on a known class of models. For context see [Wasai and Mukai, ideal associated solutions in liquid alloys](https://www.jstage.jst.go.jp/article/jinstmet1952/45/6/45_6_593/_article/-char/en). A priority claim for this particular exclusion argument requires a broader review.

## A centered version for uncertain compositions

For uncertain x and y subtract t_N from each summand of the tilted comparison. The first moment at x makes its total contribution −E[m] B. This cancellation is done algebraically before enclosing intervals. If t<0 the remaining cost is at least t(exp(t)−1), decreasing up to zero. If t≥0 use s=(n−m)B_max and lower bound by t(exp(t−s)−1). This is increasing above s, and everywhere nonnegative t it is bounded below by t(t−s)≥−s²/4. Subtract m B_max from each lower bound, leaving the count constraints linear. The scalar B is d y·v and B_max is a rigorous upper bound over the entire h interval and both composition sets.

[Joint certificate](../results/joint_proof.json) and [checks](../results/joint.csv) allow an independent change of 0.005 in each binary mole fraction, up to 0.005 in every ternary mole fraction with sum fixed, a shift of two pixels in either axis for marker 751 at the published calibration, and ratio 0.382±0.0005. The temperature sets retain the full four windows. The ternary reaction remains balanced throughout. Even at cap 0.25 the Cs-rich solid consumes at most 0.555/3=0.185 K fraction, below 0.205, and the K-rich solid needs at most 0.215/19 Na fraction, below 0.235. The binary feeds likewise exceed the solute caps. Relax the unknown mean equations independently over these assay vertices for every count, a superset of all common assay corrections. The resulting exclusions extend through 7, 5, 5, 4 and 3 units at assumed partial enthalpy bounds of 0, 2, 5, 8 and 10 kJ/mol respectively. Larger counts are unresolved by these checks. In particular this result alone cannot justify chemically stable six-unit objects or distinguish which thermal or phase assumption is at fault.
