# What the conflicting eutectics imply

## Source audit and decision

Use formula-unit mole fractions NaF, KF, CsF. [Dixon et al., §4.3.3, Table 8, Fig. 10](https://www.osti.gov/servlets/purl/3028744#page=17) explicitly discuss disagreement between sources. Their accepted manuscript has SHA256 f75397616acfa0818275a1a9f5b4a528ddb5410569e18a7f3e24f1537a3119fb. Retain the [archived nominal values](../../../mathematical-thermodynamics/overlap36/inputs/ternary.csv).

| Ref. | Source | Na | K | Cs | K/(K+Cs) | T, K | Upper markers |
|---|---|---:|---:|---:|---:|---:|---|
| 56 | [Garkushin et al.](https://doi.org/10.1134/S0036023617010041) | .24 | .21 | .55 | .2763 | 851.2 | 10a, 10c |
| 57 | [Dvoryanova](https://fizmathim.com/fiziko-himicheskoe-vzaimodeystvie-v-sistemah-s-uchastiem-ftoridov-i-iodidov-schelochnyh-metallov) | .22 | .308 | .472 | .3949 | 843 | 10b, 10d |
| 58 | Korshunov et al., as compiled by Dixon | .21 | .23 | .56 | .2911 | 839 | none used |

The online dissertation abstract (2008) is OCR with corrupt formula symbols. Table 5 gives 22.0, 30.8, 47.2 mol% at 570 °C on the matching row, consistent with 843 K after rounding. Treat 843.15 K as a sensitivity check. The methods describe DTA with heating and cooling and rates of 5–15 degrees per minute generally. The 2.5% and 7% prediction errors in the text do not supply experimental uncertainties. HTML SHA256 6e21bdac604d7c69aad5eb903ee263eb797d5d2dc70d40fde575972c029091f8. This is one source lineage. Ref. 56 remains record 15. The other two eutectics are alternatives outside its benchmark, with no new claim of direct replication.

If there is just one invariant, its possible temperature windows overlap on (841.2,849) K. But a single reported liquid composition would need maximum absolute errors of at least .049 KF, .039 CsF and .015 NaF respectively by half the range. The minimum common maximum .049 is attainable, e.g. (.225,.259,.516). These are discrepancies, not uncertainty estimates. Interpreting a plateau at a particular **bulk** composition as the exact composition of the **liquid** that first appears is a major additional assumption.

## A sign test with no liquid assay

Take dimensionless liquid p and h as in [SIMPLEX.md](SIMPLEX.md), with pure liquid standards. Coexistence with the prescribed solids fixes a supporting plane p. On a stable homogeneous liquid, g(z)≥z·p. A global curvature floor m gives additionally m KL(z‖x) on the right for contact x. For 0≤m<1 put

    u = (p−m log x)/(1−m),   z* = exp(u)/Σexp(u)
    Gᴱ(z*) ≥ RT (1−m) log Σexp(u).

This follows by maximizing the required excess above ideal. At m=0 the right side and z* require no knowledge of x. The negative of this bound is the ideal-liquid tangent-plane distance times RT. It is closely related to the usual comparison with an ideal eutectic, see [deep and elevated eutectics](https://doi.org/10.1149/1945-7111/acdd27) and the project's [prior solid-support work](../../../mathematical-thermodynamics/overlap36/theory.md). Our application imposes the actual solution-solid support and tests temperature windows, with no general priority claim.

The plane for these three sources has residuals relative to the pure solids 0, ln(1−a), ln(1−b), with a=exp(−24770/RT), b=(1−a)exp(−10448/RT) while the substitution caps are slack. The code uses the capped formula when required. At 851.2 K the sum of liquid activities must be 1.15386. At z*=(.21419,.32427,.46154) the excess must reach at least 1012.86 J/mol (rounded), while at x the reported composition only demands 782.78 J/mol. Study 38 and SP yield about 745 and 625 J/mol at z*. The ideal crossing is bracketed near 813.8274 K. The sign tests use interval calculations on the individual windows directly and do not depend on uniqueness of the ideal crossing.

| Nominal contact | Lower bound on required excess over the full ±10 K window, J/mol | With both penalties reduced 2 kJ/mol |
|---|---:|---:|
| 56 | 739.33 | 436.09 |
| 57 | 516.54 | 214.31 |
| 58 | 408.21 | 106.54 |

Thus any everywhere nonpositive excess fails these requirements. This includes independent ideal associates if the separate species retain their pure monomer standard states and no additional pure-state renormalization is allowed. In that case Σexp(p)≤1 from group normalization. General multimer pure states, excess interactions and replacing the solids are outside this exclusion. A 5 kJ/mol penalty reduction leaves the sign test open. LiF–KF–CsF gives a negative lower bound, a control where this argument alone is inconclusive. See [point checks](../results/monomer_points.csv) and [windows](../results/monomer_windows.csv).

A related test asks whether an added mechanism can lower the parent Gibbs energy everywhere. Fix z=(.209,.323,.468) and bound RT z·p−G_parent(z) across the 10 K window. For ref. 56 the correction must be positive at z by at least 9.85 J/mol for Study 38, or 120.29 for SP. Thus minimizing a new coordinate that always retains the unaltered liquid as a trial state cannot suffice. The Study 38 margin is particularly small. This conclusion disappears in the other two windows. The calculated three-solid invariant for Study 38 is 840.79 K at (.2086,.3230,.4685), and for SP 836.55 K at (.1985,.3144,.4871). These are numerical coexistence roots. They must be distinguished from a predicted final melting point at the reported composition. [Corrections](../results/parent_sign.csv) · [Roots](../results/parent_invariants.csv).

## Which measurements demand a strong response?

Use the same phases, binaries and dimensionless thermal change as the [global spread test](SIMPLEX.md). At U=937.671568627451 K impose the floor m=.3 and ceiling M=1.6 across the simplex. With **ref. 57** fixed exactly, a construction now exists for all 19 upper markers. RMS 8.35 K and peak 9.40 K for these 19. Both source subsets and the 843.15 K alternative pass. The necessary contact, binary, temperature, stability and thermal signs were checked by interval arithmetic. This is a mathematical compatibility example with freely chosen tangents. The original benchmark still fails. [Comparison](../results/source_fit.csv) · [Contacts](../results/source_trials.csv) · [Checks](../results/source_checks.csv).

For any ordered pair of feeds i,j, compare the drive of the same trial crystal at each, including its actual enthalpy correction. Its mixing entropy cancels. Apply the two-sided support of SIMPLEX.md to the liquid potential difference at U, and restore the known temperature changes. For a robust upper bound choose any probability s and u≥0, r=(w+us)/(1+u), with crystal composition w. The normalized support of Δ is at most (1+u)KL(r‖xᵢ)+u KL(s‖xⱼ) by the two log-sum inequalities. Round trial s,u and reconstruct r exactly. This bound is linear in the weighted inequalities. Within each solution family check the pure host and cap endpoints, since the maximum support is convex in w and the remaining cost differences are affine. The interval proof in [alternatives.py](alternatives.py) needs neither a fitted surface nor an assumed last crystal.

* At the lower edge for marker 750, the absence of solids at the high edge for 749 excludes all Cs-rich trials. Marker 752 excludes the K-rich trials. Hence NaF survives and the other phases are absent up to final melting under the checked thermal signs.
* The lower edge for 751 requires a final melting temperature above **914.04 K** at the reported ref. 56 composition. Otherwise all crystals would already be absent at the lower edge for 751. The ref. 56 report is 851.2 K.
* At the ref. 58 composition marker 751 similarly forces above 854.88 K. Knowing the NaF survivor at 750 strengthens this to **above 885.84 K**, compared to 839 K.

[Bounds](../results/source_bounds.csv) use local aliases 770, 771 and 772 for refs. 56–58. The implications use only the upper windows as data, so they apply even if no exact eutectic is imposed. They condition on the curvature class, thermal continuation and solid options. Distinguish each feed's last melting from the first liquid that may appear elsewhere in the same solid assemblage.
