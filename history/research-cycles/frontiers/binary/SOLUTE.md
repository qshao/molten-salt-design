# Two liquidus readings constrain a molecular model

[Plan and amendments](PLAN.md) · [Survey of five pure-terminal binaries](../results/binary/solute_survey.csv) · [Uniform and mixed sizes](../results/binary/solute.csv) · [86 interval exclusions](../results/binary/solute_checked.csv) · [30 interval existence examples](../results/binary/solute_open.csv)

## Experimental question

Use two squares from one replot of the same historical NaF–CsF work. Keep CsF as solute and NaF as solvent. For the original temperatures and compositions the larger Na fraction has the higher temperature. That ordering survives all stresses reported in the table below. The provenance and concerns about readout of the two series in [Fig. 6 of Lipkina et al.](https://ars.els-cdn.com/content/image/1-s2.0-S0022311522003877-gr6_lrg.jpg) are in [the source analysis](../solids/NA.md). The corresponding markers in the [1987 review](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=10) differ sufficiently to weaken the result. This makes primary verification important. The [1960 paper](https://doi.org/10.1021/j100835a502) was identified, its numerical data table remains unavailable here.

| Identifier | Pixel x,y | CsF fraction | Temperature K | Requirement |
|---|---|---:|---:|---|
| 64 | 517,176 | .150402 | 1239.900 | Still partly solid at B = 1229.900 |
| 65 | 703,358 | .250134 | 1170.008 | Wholly liquid at A = 1180.008 |

Take these as equilibrium last melting and preserve the two pure crystals, unchanged references, stable homogeneous liquid, normal upper crossing and no other solid. At B the CsF crystal cannot precipitate from the lower CsF fraction if the higher one is liquid. This follows from Gibbs–Duhem, since ∂μ_CsF/∂x_CsF≥0. Thus NaF must precipitate. The sole heat hypothesis is a lower bound H on the **partial heat of transfer of NaF** into the second liquid, averaged with weight T⁻² over A to B. It includes fusion. Neither a phase temperature derivative at the eutectic nor a calorimetric model at a distant temperature is needed.

Let z<w be solute mole fractions, D=−log a_solvent relative to pure liquid, d=ΔG_fus(B)/(RB), δ=H(1/A−1/B)/R. The data imply

    D(z,B) < d,     D(w,B) > d+δ.                                      (1)

Here d=.0991873. For a 30 kJ/mol hypothesis δ=.124042. With temperature and composition boxes, lower B and increase A to their permissive limits. Use smallest z and largest w by monotonicity. Apply the heat bound over the new range at the actual second composition. A two-pixel marker plus two-pixel calibration stress permits ±4/1865 in composition and ±2000/1302 K in temperature. This allows calibration variations independently, hence includes common ones. The additional .005 assay stress is separate. No width is known for the experiment from the graphic.

## Differential bound for arbitrary pure and mixed aggregates

Consider the full, ideal mixture of neutral associates defined in [MIXED](../physics/MIXED.md). Group size m counts neutral salt units with k solute units. Allow arbitrary internal partition weights at this one temperature. Put η=log(a_solute/a_solvent). In the potential gauge used here

    Σ P_mk = 1,   P_mk = a_mk exp(kη−mD),   z=E[k]/E[m].

All weights are nonnegative. Pure normalization gives Σ a_m0=Σ a_mm=1. The derivative y=dη/dD=1/z by normalization. Differentiate again to obtain

    −d log y/dD = E[(m−ky)²]/E[m].

Let Q(D)=1−Σ a_m0 exp(−mD), r=Q′/Q and b=−Q″/Q. Q is the probability that an associate contains solute. On that subpopulation the conditional mean of m−ky is −r. The pure-solvent part of the second moment is Q b. If every solute-bearing size is at most n then E[m]≤Q(n+r). Jensen gives

    d log z/dD ≥ (b+r²)/(n+r) = −d log(n+r)/dD.

Consequently z(D)[n+r(D)] is nondecreasing. The condition from (1) is

    z[n+r(d)] < w[n+r(d+δ)].                                      (2)

For equal sizes this is the monotonicity of mean solute count conditional on at least one solute. For arbitrary sizes it follows without assuming a constant mean size. Equality in the differential bound is possible if all solute-bearing groups have size n and the same k. This limiting statement does not assert compatibility with both pure normalizations and integer counts.

For unknown pure weights through n, fix r(d+δ). The weights now lie on a simplex with one additional linear constraint. A linear-fractional objective r(d) with positive denominator takes its minimum at a vertex, hence with at most two positive entries. For every such pair of pure sizes multiplying (2) by the two positive denominators reduces the sign test to a quadratic on [0,1]. [solute.py](solute.py) uses this calculation. The survey uses 0.5, 0.75 and 1 times the pure fusion enthalpy at B as hypothetical H. With source labels kept separate the strongest analytical restriction is the square pair above. At full fusion scale it excludes all sizes through four. Other systems in the five-binary survey exclude at most monomers by this test. Pooling the .40 NaF points across sources excludes even eight. That result is compromised by inconsistent branch ordering and source uncertainty.

## Integer count test with a constructive converse

Use the two states at D=d and D=d+δ, within the range of (1). Since the model has positive pure weights of each species, the associated solute fractions are strictly increasing with D. For the change u in η,

    δ/w < u < δ/z,    P′_mk = P_mk exp(ku−mδ).

At fixed u these are linear feasibility constraints on the first distribution P. Both distributions must sum to one. Pure-solvent normalization requires Σ P_m0 exp(md)=1. We need Σ P(mz−k)<0 and Σ P′(k−mw)<0. A **strictly positive** solution on all allowed counts suffices for the reduced test. Indeed solve Σ P_mm exp(−m p)=1 for p, the solute potential at the first state. The left side decreases continuously from infinity to zero. Recover the partition weights by removing the field factors, using η=p+d. Both pure normalizations then hold. The resulting ideal model is strictly stable in the interior from the second moment. This proves existence for (1) at one comparison temperature only. No measurement of group size, entire phase diagram, or thermal continuation is implied.

For an exclusion cover u by dyadic intervals. Use the most favorable exponential endpoint in each component of every inequality, including both signs of normalization written relative to ΣP=1. Find a nonnegative weighted sum of the six resulting rows with every coefficient strictly positive. The [standalone checker](check_solute.py) reconstructs B,A,d,δ,z,w directly from marker and calibration integers and the pure equation with 45-digit interval arithmetic. It verifies exact subdivision coverage and positivity for every integer count. All 207 cells passed. The [positive check](solute_open.py) uses interval determinants to reconstruct three weights from the exact equalities, checking every positivity and both strict signs. The smallest of the composition slacks is above 6.58×10⁻⁷. The first open size is therefore sharp for these reduced two inequalities with the stated input extremes. The mathematical witnesses have many arbitrary weights. They are ineligible prediction models. The [180 synthetic controls](../results/binary/solute_random.csv) also test the differential and fixed-field inequalities on known solutions.

| Assumed H in kJ/mol | Nominal mixed / equal | ±2 px mixed / equal | ±2 px and ±.005 mixed / equal |
|---:|---:|---:|---:|
| 15 | 2 / 2 | 2 / 2 | 2 / 2 |
| 20 | 3 / 4 | 2 / 3 | 2 / 2 |
| 25 | 4 / 5 | 3 / 5 | 3 / 4 |
| 30 | 6 / 6 | 4 / 6 | 4 / 5 |
| 32 | 7 / 7 | 4 / 6 | 4 / 5 |

Each entry is the smallest cap in a mixed population or the smallest common size, respectively. Compare the two inherited transfer heats of about 32.24 and 32.68 kJ/mol at the nominal pair. These are model estimates. The gap with an alternative replot and the effect of additional temperature error [make direct confirmation a priority](SMOOTH.md). Small neutral groups with interactions, long-range correlations and a separate molecular background are outside the tested class.
