# From the six-neighbor network to a directional contact model

[Original comparison](NETWORK_DESIGN.md) · [Projection rules](REDUCTION.md) · [Solid design](SHARED_DESIGN.md) · [Verification](BOUNDS.md) · [Sources and event labels](DING.md)

## Model and budget

All liquid energies are per mole of formula units, in J/mol. Use L, N, K for LiCl, NaCl, KCl. Each has one cation per chloride. The model is confined to this common-anion system. It represents effective short-range order. It contains no explicit electronic degrees of freedom.

The [network](network42.py) uses six equivalent neighbors and three undirected edges per cation. With directed probabilities P, impose Pᵢⱼ=Pⱼᵢ=vᵢⱼ and row sums x. Minimize at fixed composition and temperature

    gᴱ = 3RT Σ Pᵢⱼ ln(Pᵢⱼ / xᵢxⱼ) + 3 Σ_{i<j} vᵢⱼ Δgᵢⱼ
    Δgᵢⱼ = Aᵢⱼ + (BᵢPᵢᵢ + BⱼPⱼⱼ)/(Pᵢᵢ+Pⱼⱼ+2vᵢⱼ) − 2900 xL 1_{ij=NK}.

The first sum is over the full directed table. Add the ordinary ideal mixing free energy once. This uses the equal-coordination pair approximation and symmetric pair normalization of [Pelton and Chartrand, Eq. 25](https://www.crct.polymtl.ca/courses/18-MQM-II.pdf#page=4). Values are reconstructed from [Lu et al., Eqs. 16–20](https://doi.org/10.1360/TB-2019-0416) and [Yingling et al., Eqs. 10–15 and 23](https://doi.org/10.1016/j.jct.2022.106974), with the latter checked against a [public copy](https://www.scribd.com/document/882507187/Thermodynamic-Measurements-and-Assessments-for-LiCl-NaCl-KCl-UCl3-Systems). These calculations share assessed data and project pure standards. Original database parity is unverified.

| Pair in order | A | B first | B second |
|---|---:|---:|---:|
| LN | −1562 + 0.2T | 0 | 0 |
| LK | −4884.6 + 1.1T | −864.7 − 0.3805T | −1147.3 + 1.5416T |
| NK | −695.5 | −67 | 0 |

The suffix 1 retains the last term of Δg, 0 deletes it. The full 11-coefficient literature reconstruction is an **external comparator only**. Reduced models delete both B values (lead), or fold the equimolar random-contact average into A (center). The odd variant preserves the antisymmetric LK contribution. The freeze variant evaluates both LK B values at 627.15 K, the historical binary reference, while enthalpy uses their intercepts. Thermal keeps the frozen symmetric part and multiplies the difference by T/627.15. For these last three reductions take the equimolar random value on NK. These are finite projections, without continuous liquid optimization. The largest reduced network uses eight resulting liquid numbers plus coordination and reduction rule. Its constants inherit information from a larger assessment, and a choice based on the examined measurements is exploratory. Count the reference temperature as an additional choice if it remains adjustable. No elevated-budget hypothesis qualifies for promotion.

Projected derivatives follow from a Schur complement over the internal pair variables. The excess heat capacity includes the relaxation of the pair populations. Comparing the minimized value at neighboring states independently tests the projected Hessian, partial potentials, enthalpy and heat capacity.

## What the network comparison taught us

First separate Li–Na liquid and solid changes. On nine binary readings, the archived liquid and crystals yield RMS 9.23 K and worst 12.77 K. Using the new liquid alone yields 9.59/13.46 K. Changing the crystal alone gives 6.68/13.90 K. Changing both gives 6.93/14.80 K. The better RMS comes principally from the crystal, while the worst error increases. The new solid raises the binary consolute temperature from 524.01 to 658.55 K, affecting phase splitting near the ternary invariant. [Scores](results/net_scores.csv) · [Critical points](results/critical.csv).

With the common crystal at W=100 kJ/mol the full network changes from 24.56 K worst on Lu ternaries without the conditional exchange to 8.94 K with it. The leading, equimolar and odd approximations with the exchange retain worst errors of 25.65, 23.25 and 13.75 K. Keeping the contribution from like pairs is material. The frozen and thermal projections reach 9.81 and 8.68 K. They each lose five of the 14 Basin liquidus readings. Over the 100 temperatures their worst errors rise to 23.75 and 24.95 K. Their binary heats have RMS 445 and 417 J/mol, compared with 138 J/mol for Study 38 and 536 J/mol for full1. [Heat comparison](results/caloric_scores.csv) · [Binary events](results/basin_temperatures.csv).

## A more compact mechanism

The network supports testing a conditional Na–K interaction while retaining the existing binary limits. [First comparison](RESIDUAL_DESIGN.md) and [directional test](DIRECTION.md) record the choices. Use the Study 38 base with shared radial and blocking terms. Replace the higher-order overlap and repeat terms **only in this local family**. The random-contact model gives a leading −8700 xL xN xK. An alternative disjoint three-site partition favors configurations containing all three species by 4350 J/mol per triplet. For random independent occupations with probabilities p the relative partition is

    Z = 1 + 6 pL pN pK [exp(4350/(Rτ))−1].

The free variant sets p=x and adds −RT ln Z / 3. The closed variant chooses p so that the mean occupancy remains 3x and adds RT[Σ xᵢ ln(pᵢ/xᵢ) − ln Z / 3]. This is the Legendre transform of the local log partition relative to the multinomial reference. See [trimer42.py](trimer42.py) for the scalar occupancy equation and projected covariance. Set τ=T for fixed energy or τ=627.15 K for a constant multiplicity. Even the best of these symmetric variants misses by 12.84 K on the nine ternary readings. [Results](results/tri_scores.csv).

In [direction42.py](direction42.py) take the first moment of an additional neighboring contact. Count two allowed environments adjacent to Li, one adjacent to Na and zero adjacent to K. The mean is 1+xL−xK. Reverse the assignment as a control. The correction is

    Δg = −8700 θ xL xN xK [1 ± (xL−xK)].

For smallH and smallS choose + with θ=1 and T/627.15, respectively. The other direction is largeH or largeS. The integer multiplicities express an ansatz about asymmetric local packing. An entropy proportional to the expected number of contacts assumes independent state-count gains per allowed contact. Neither assumption follows uniquely from the data. The factor of three comes from the external six-neighbor convention and is combined into the inherited exchange scale. The local equation uses five inherited choices plus this scale, the fourth-site rule, its direction, thermal choice and reference temperature. None was continuously fitted. The domain choice happened after examining failures. Extending this construction to another system requires fresh withholding and an explicit accounting of additional choices. There is no general selector here.

## Checks

* The [derivative audit](results/network_derivatives.csv) spans 1,350 states in 25 liquid laws. Maximum composition gradient, Gibbs–Duhem and projected second derivative differences were 1.87×10⁻⁵, 1.95×10⁻⁵ and 5.09×10⁻⁵ in molar SI units. Enthalpy and Cp discrepancies were below 5.3×10⁻⁶ J/mol and 5.1×10⁻⁸ J/(mol K). Among [2,500 states](results/network_populations.csv), the least relative liquid curvature was 0.877 times ideal and the largest internal gradient was below 2×10⁻⁷ J/mol before the edge factor. These are samples.
* In [675 edge checks](results/network_limits.csv), adding a fraction 10⁻⁷ of the missing ion changed the surviving excess potentials by at most 0.00292 J/mol. At 10⁻⁹, four of twelve direct binary64 comparisons of full1 and thermal1 failed. Subtraction to form the minority diagonal population leaves an ill-conditioned Hessian. A [49-decimal solver](dilute42.py) works in log ratios of all cells with explicit row constraints. It finds a surviving-component difference below 8×10⁻⁶ J/mol at 10⁻⁹ and converges through 10⁻²⁰. [Dilution checks](results/dilution.csv). Use exact binary evaluations on faces.
* [Interval calculation](stable42.py) covers the **whole liquid triangle** and 450–1500 K for smallH and smallS. For ideal-normalized excess curvature B on the two-dimensional tangent plane write hᵢⱼ for the second derivative along eᵢ−eⱼ divided by RT. Then tr B=Σ xᵢxⱼhᵢⱼ and det B=xL xN xK [hLK hNK−(hLK+hNK−hLN)²/4]. The trace and determinant of 0.8I+B are positive in all 4,713 terminal boxes over 42 model-temperature slabs. Rational area checks cover the simplex and the code compares the independent formula to analytic derivatives. Thus the liquid Hessian is at least 0.2 times ideal in the interior, with lower-dimensional limits by continuity. The calculation treats binary64 constants as fixed. [Slabs](results/directed_stability.csv). This does not address parameter uncertainty, alternative phases or other salts.
