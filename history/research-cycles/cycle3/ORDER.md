# The local slope and enthalpy test

## Claim and scope

At the nominal readings, a broad class of stable liquids with moderate curvature and normal thermal response would need a worst error of at least **24 K** among four upper transitions. With the specified composition, instrument and four-pixel reading allowances the floor is **11 K**. A larger allowance can make the test inconclusive. This is a conditional result for a class of equations and fixed phase options. No intrinsic experimental noise floor is claimed.

Use [the measurement audit](SOURCE.md). A is the historical 6b marker 713, 985.106 K at NaF fraction .405192, and B is S5 heating D17, 1037.3 K at .40. Both use nominal LiF/(LiF+CsF) = .35. Use two binary readings, IDs 106 and 120 at LiF fractions .55 and .25, to limit the possible activity of the equimolar LiCsF₂ solid. D18 is kept in the numerical panel and [separate sensitivity results](results/budget.csv). No substitution of S5 events or adjustment of observations was made.

Let ε be the proposed error tolerance. At Tₐ = Tobs,A + ε the liquid must be stable at A. At Tᵦ = Tobs,B − ε it must permit precipitation at B. Require Tᵦ > Tₐ, ordinary melting with no reentrant liquid, one liquid and the archived solid options. At Tᵦ the two binaries must be liquids as well. Both have observations below 850 K including stated widths. Retain the pure standards and the specified solid thermochemistry. Include the entire 0 to 8.5 mol% range for Li in NaF.

## A necessary inequality for the Na-rich branch

For a fixed trial solid composition y write D(x,T) = y·μ(x,T) − gₛ(y,T). Let H be the reciprocal-temperature mean change in enthalpy on melting into the liquid at A at fixed y. In symbols

    H = [D(A,Tₐ)/Tₐ − D(A,Tᵦ)/Tᵦ] / (1/Tₐ − 1/Tᵦ).

This is a partial molar combination including the solid contribution, not the molar heat of mixing. The Gibbs–Helmholtz identity gives its meaning even for a metastable continuation. Testing the same solid at both temperatures is valid because the hot liquid at A must be stable against every allowed solid. For success on this branch we need

    H (1/Tₐ − 1/Tᵦ) ≤ [D(B,Tᵦ)−D(A,Tᵦ)]/Tᵦ.

Bound the right side using only curvature. Write d = B−A and x(t) = A+t d for 0 ≤ t ≤ 1. On this segment assume the eigenvalues of the liquid Hessian divided by RT, measured in the ideal metric Σ dxᵢ²/xᵢ on the tangent plane, are in [m,M]. Gibbs–Duhem gives the derivative (y−x)ᵀ H_g d. Subtract the central multiple (M+m)/2 of the metric. The remainder has operator norm at most (M−m)/2. Apply Cauchy–Schwarz pointwise and again to the integrated product. This gives the upper bound

    (R/2) [(M+m) P + (M−m) Q]
    P = Σ yᵢ ln(Bᵢ/Aᵢ)
    Q² = [Σ dᵢ ln(Bᵢ/Aᵢ)] [Σ yᵢ² ln(Bᵢ/Aᵢ)/dᵢ − 1].

The logarithmic quotient equals 1/Aᵢ for dᵢ = 0. The second factor is the integral of ‖y−x‖², so Q is convex in y. The trial enthalpy is affine in y for the archived Henrian solid. It suffices to test the two endpoints. The ideal entropy of solid mixing cancels exactly from H.

For the nominal heating pair at ε = 10 K, taking [0,2] as a conservative local curvature range gives H at most 0.011 J/mol for pure NaF and 29.91 J/mol for the 8.5% solution. This tiny number reflects the reversed order of the measurements on a nearly axial path. At the identical Li/Cs ratio the pure sodium chemical potential increases with Na fraction in any strictly stable liquid, so the exact pure-host composition change has the opposite sign to that required. The integral product estimate loses a little precision. Compare [the calculation](limits42.py), [the thermal response of 32 controls](results/pair_h.csv) and [floors from the exact nominal formula](results/pair_floor.csv).

## Other phases

At Tᵦ require at least 0.2 times the ideal curvature from B to pure LiF, pure CsF and the two binary feeds z. The supporting plane inequality is

    z·μ(B) ≤ g(z) − m RT Σ zᵢ ln(zᵢ/Bᵢ).

This follows by applying the tangent inequality to g−m g_ideal, including its finite limit at zᵢ=0. Pure liquid references give g=0 at the vertices. For the binary at .55, an admissible all-solid assemblage uses 10% LiF and 90% LiCsF₂. At .25 it uses 50% CsF and 50% LiCsF₂. Fractions use the salt formula-unit basis. The liquid at each binary must be at least as favorable as that assemblage. Combine their bounds with weights 5/6 and 1/6, respectively, to bound the equimolar chemical potential. All three remaining solid drives are negative in the principal cases. This step uses binary stability at the high temperature. It requires no ternary calorimetry or fitted binary functions.

## Uncertainty and independent checks

[Directed uncertainty calculation](boxes42.py) uses exact rational vertices and interval arithmetic at 42 digits for the scalar expressions. For upper bounds drop the favorable lower-curvature term (P≤Q). Replace Q by the product of maximum metric lengths using each component's minimum on both boxes. Use ln(1+dᵢ/Aᵢ) ≤ dᵢ/Aᵢ with the sign-appropriate lower or upper denominator for an upper bound on P. The resulting majorant is convex in d so vertex pairs suffice. Normalized positive mass boxes are contained in the convex hull of their normalized vertices. The isopleth coordinates are bilinear in sodium fraction and Li share, so their corners suffice too.

The [combined calculation](all42.py) moves A up in temperature and B down. It permits independent plot-center offsets in both coordinates, shared axis calibration offsets (one pixel per end), and either .35 or any Li share up to 1/2.85. The prepared batch may be as small as 100 mg. For each weighed salt allow a separate ±0.1 mg perturbation before normalizing, using [abridged atomic weights](https://ciaaw.org/abridged-atomic-weights.htm). Apply a separate 3 K instrument allowance to S5. This stress test does not establish batch homogeneity or composition of the aliquot. The a priori last-digit rounding alternative allows each S5 fraction to vary by ±.005 with the sum preserved, in place of weighing variation. No such intervals have been added to the strict ledger.

| Scenario | Minimum H required of class | ± pixels per marker | Worst-error floor K, tested integer ε |
|---|---:|---:|---:|
| Nominal, exact grid and temperatures |22 kJ/mol|0|24|
| Mass, calibration and instrument |22 kJ/mol|2|17|
| Same |22 kJ/mol|3|14|
| Same |22 kJ/mol|4|11|
| Same |15 kJ/mol|3|11|
| Same |15 kJ/mol|4|Inconclusive at 10|
| Rounded S5 fractions, calibration and instrument |22 kJ/mol|3|11|
| Same |22 kJ/mol|4|Inconclusive at 10|

For 22 kJ/mol and four pixels the margin is 44 J/mol at 10 K and only 0.36 J/mol at 11 K. Treat the latter as a mathematical limit of the specified scenario. Changing the 1965 measurement uncertainty or admitting a different phase can change it. [15 kJ/mol tests](results/combined.csv) · [22 kJ/mol tests](results/strong.csv) · [All stress scenarios](results/boxes_summary.csv).

[Local interval verification](verify42.py) encloses all interpolation paths in the first four pixels of these scenarios for 980–1042 K. It evaluates composition directional derivatives directly from the equations and obtains generalized eigenvalues using the trace and determinant in the ideal metric. The [bounds](results/verify42.csv) on the small prism are 0.300–1.926 for Study 38 and 0.756–1.535 for SP, rounded outward. The respective lower bounds for the two Na-rich melting enthalpies are 24.71 and 22.66 kJ/mol for Study 38 and 29.16 and 26.57 for SP. [Derivative checks](results/derivatives42.csv) use the earlier implementations. The curvature floor on paths to other phases follows from [cycle 1 for Study 38](../cycle1/REVIEW.md) and [36 subdomains for SP](results/sp42.csv), verified by [sp42.py](sp42.py). These enclosures use the archived constants. They cover the asserted model ranges only. Both equations already fail at least one of the binaries.

**Research consequence.** A smooth new term faces a source-ordering problem even before estimating its strength. Test a promising molecular term on the distinct numerical sources and put its local caloric and curvature predictions beside the two inconsistent readings. A high-curvature feature invented solely to pursue one mark has no independent physical support.
