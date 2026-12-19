# Two minima can conflict without either one being a three-solid eutectic

This is a conditional test of the LiF–KF–RbF reports. The record IDs are the primary keys throughout. Here A is **517** at (.50,.24,.26), 714.15 K, and B is **523** at (.40,.325,.275), 713.15 K. Some earlier notes use the opposite letter convention. The [archive](ARCHIVE.md) and [cycle 1 review](../cycle1/REVIEW.md) give the event qualifications. Only B has a reported ±10 K width.

## Physical assumptions and result

Consider equilibrium melting in a connected temperature interval at fixed pressure. Above final melting the homogeneous liquid is stable against every allowed solid. Below first melting no trial liquid lowers the all-solid energy. At an equilibrium minimum where the two temperatures coincide the liquid composition equals the average composition of the solid products. Along the K–Rb solid solution trough such congruent conversion of an assemblage can occur at a stationary temperature without a three-solid eutectic.

Assume the proposed products are pure LiF and one K/Rb solution, with no other product in the reaction. They need to account for all the material. This makes the solid KF fraction w = x_K/(1−x_L). We explicitly test both the regular K/Rb solution and Study 39's two-contact alternative. A new product or a kinetic event changes the question.

**Both reports cannot be such minima** for Study 38 or the project SP liquid under either crystal convention. The result holds for temperatures anywhere between 693 and 735 K, and even with up to two mole percentage points transferred among the three components independently at each feed. There is no calibration step. This is a curvature test of entire classes of liquids, insensitive to affine energy shifts. It does not rule out two last-melting observations, two first-melting observations or one minimum and one separate arrest.

## Proof by comparing the hotter proposed minimum to the cooler feed

Let f be the liquid Gibbs energy per mole of constituent salts, and s the energy of the proposed solid assemblage. Use the same reference and temperature for both. For any differentiable function define

    D_f(y,x) = f(y) − f(x) − ∇f(x)·(y−x).

At the hotter minimum x, the liquid has the same value and tangent as s. The two solids fix the three potentials, including the derivative along the solid solution. At the other reported composition y the homogeneous liquid must already be stable at this temperature, so f(y) ≤ s(y). Consequently

    D_f(y,x) ≤ D_s(y,x).

This remains true if the two temperatures coincide. The minimum at y requires complete melting at or below the hotter temperature. A violation in both directions excludes both possible orders.

Write h(w) for K/Rb mixing Gibbs per mole divided by RT. Pure contributions cancel. Take h = w ln w + (1−w)ln(1−w) + 2500 q/(RT) + c q², q=w(1−w). The regular case has c=0. The collective case uses c=16 ln(1.5)(1−1098/T). The perspective identity gives

    D_s(y,x)/(RT) = (1−y_L) D_h(w_y,w_x).
    KL(y|x) = KL₂(y_L|x_L) + (1−y_L) KL₂(w_y|w_x).

Here KL is relative entropy on the composition simplex and KL₂ is its two-state form. At 713.65 K on the nominal feeds the regular solid allows a ratio D_s/(RT KL) of only 0.146 for A→B and 0.124 for B→A. The collective solid allows 0.307 and 0.260. Compare [all diagnostic values](results/trough_diagnostics.csv).

### Bound over the whole composition and temperature region

Use the following sufficient liquid inequality on the convex hull of the two neighborhoods, with tangent directions v on the simplex.

    vᵀH_f v/(RT) ≥ a Σ vᵢ²/xᵢ + b v_L².

The proof reuses the cycle 1 outward interval kernel. It restricts to the LKR face, encloses the thermal pair terms, radial Hessian, directed blocking terms and the two statistical contributions, subtracts the right-hand side, and tests both principal pivots in the basis Li−Rb, K−Rb. For SP the alternative kernel evaluates the empirical pair polynomials and both derivatives in their symmetric extension. The surviving sufficient pairs are (a,b)=(.95,5) for Study 38 and (.80,5) for SP over at least ±.02. Several tighter attempted enclosures failed. An unsuccessful enclosure is inconclusive. The two models have different larger certified boxes. The original five-component test is repeated for a scalar comparison in [local_curvature.py](local_curvature.py).

For the solid set κ ≥ sup q h″(w) over the domain. The regular contribution is 1−5000q/(RT). Add at most 4 ln(1.5)(1098/693−1) for the collective term, since q(6q−1)≤1/8. Define Δ as the magnitude of the Li difference between the two feeds. In the allowed total variation polygons let S and T′ be the smallest K+Rb amounts in A and B respectively, S≤T′. Let q₀ be the smallest q along either fraction interval. Compute

    M = max |x_K y_R − x_R y_K| / Δ.

The denominator is positive in the ordered product of the polygons. Holding one argument fixed, the ratio for each sign is linear-fractional in the other. Both maxima can be taken at polygon vertices. Hence

    (1−y_L)(w_x−w_y)² ≤ M² Δ² / (S² T′),

in either ordering. Integrating the curvature bounds and using 2(u−v)² ≤ KL₂(u|v) ≤ (u−v)²/(2q₀) gives

    [D_f(y,x) − D_s(y,x)]/(RT Δ²)
        ≥ 2a + b/2 − max(κ−a,0) M²/(2 q₀ S² T′).

Positive means an exclusion. The rational replay uses 8.314<R<8.315 and an upper series bound on ln(1.5). At ±.02 the conservative margins in J/mol are 91.26 and 28.75 for Study 38, 85.03 and 10.78 for SP, regular then collective. Under just a scalar 20% ideal lower bound, the regular case is excluded at nominal compositions, while the collective one is unresolved.

| Certified liquid hypothesis | Largest tested redistribution still excluded, regular | Collective |
|---|---:|---:|
| 0.2 ideal | 0.3 pp | inconclusive |
| 0.5 ideal | 1.8 pp | 0.5 pp |
| ideal lower bound | 4.0 pp | 1.5 pp |
| Study 38 metric | 4.0 pp | 2.2 pp |
| SP metric | 3.5 pp | 2.0 pp |

These are sufficient radii on a finite list, independent of any laboratory assay distribution. The bounds combine continuous interval arithmetic with exact rational geometry. See [local metric](local_metric.cpp), [subdivision results](results/anisotropy.csv), [geometry script](trough_exclusion.py) and [rational margins](results/trough_bounds.csv). This result permits changes to pure chemical potentials and to parts of the liquid energy affine along the test direction. It constrains a response in composition space. It does not require a particular molecular origin.

## Finite melting widths

The exact-minimum test alone gives no quantitative temperature span. A separate [thermal inequality](THERMAL.md) allows a finite one. It asks if two upper crossings and just one lower dry state can all be reconciled with the curvature and the caloric response.
