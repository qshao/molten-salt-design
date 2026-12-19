# Two first-melting events in one source

[Panel 10c of the accepted manuscript](https://www.osti.gov/servlets/purl/3028744#page=19) includes a low dot centered at (602,1031.5) over the phase lettering. It resembles the other symbols in size and shape but overlaps text. The nominal temperature is 818.01 K. The low dot at (565,992.5) is 849.93 K. They are indices 25 and 20 in the [separate ledger](../results/low_symbols.csv), both from Garkushin as replotted by Dixon. The following result is conditional on both symbols being real, distinct **first-melting** events on heating, with the usual transition from an all-solid state to a strictly lower energy upon admitting liquid. If either interpretation is wrong, withdraw the result for these data. The method remains applicable elsewhere.

## Result

Take bulk NaF=.42. At 828.01 K, if both errors are less than 10 K, the first specimen must already permit liquid and the second be dry. With independent two-pixel shifts on both centers and scale endpoints the comparison still holds at 831.30 K. The largest possible first reading plus 10 is 831.28241 K rounded up, the smallest second reading minus 10 is 836.65757 K rounded down. Use the original phase options. At this temperature any convex ternary liquid with a relative curvature ceiling M and the indicated NaF–CsF binary must satisfy the following bounds.

| Binary liquid function | Nominal marker positions, 828.01 K | ±2 px shifts, 831.30 K |
|---|---:|---:|
| Study 38 | M>4.05 | M>3.625 |
| Project SP | M>3.75 | M>3.345 |

These use **no ternary thermal change or eutectic**. The alternative 843 K mild-curvature class extending Study 38 has M≤1.675 at 831.30 K, so it cannot explain this pair either. The uncertain symbol makes this a diagnostic. It cannot decide which thermal arrest actually occurred.

## Proof by two supports

Use r relative to pure crystals, and compare all Gibbs energies on the same scale. For v=K/(K+Cs) below the ternary solubility b₀ the all-solid hull has one support

    S(v)=(0, log v+10448/(RT), log(1−v)).

This follows from coexistence of pure NaF with the K-in-Cs substitutional solid at fraction v. Each bulk feed lies strictly inside its tie line. The cap is slack and the K-rich solid lies above this plane. The dry hull is differentiable there, with G_solid/RT=(1−n)[v log v+(1−v) log(1−v)+10448v/(RT)]. Denote the ratios of the first and second feeds by a and b respectively. Both are below b₀, even with the plot stress.

At the dry feed, S(b) must lie below the liquid everywhere. Otherwise an infinitesimal amount of a cheaper liquid and a small change in the dry residue would lower its energy. At the wet feed S(a) cannot support the liquid everywhere. Take a minimizer y of g(y)−y·S(a) with value −δ<0. This minimizer can lie on a face. For an ideal logarithmic singularity with regular excess it is internal. In general, upper curvature Mh−g convex gives an upper support

    g(z) ≤ z·S(a)−δ + M KL(z‖y)

on the occupied face of y. This follows by stationarity in its relative interior. The expression is vacuous off the face. For any plane P below g, maximizing z·[P−S(a)]−M KL(z‖y) gives

    Σ yᵢ exp[(Pᵢ−Sᵢ(a))/M] ≤ exp(−δ/M) < 1.

Use S(b) as P and then a binary liquid tangent in NaF–CsF, with Na residual ≥0 and Cs residual ≥s. The latter tangent is only required on that binary. In the exponential sum its K contribution is zero. Consequently y_Cs>0 and necessarily

    exp[(s−log(1−a))/M]−1 < y_K/y_Cs < [1−((1−b)/(1−a))^(1/M)]/[(b/a)^(1/M)−1].

If y_Cs were zero the dry-plane test would already fail. The measured separation forces the first liquid to be K-poor, but the prescribed binary can prevent such a K-poor liquid from becoming stable. This test also works for arbitrary binary supports and different substitution penalties as long as the two solid tangents differ by the stated logarithms. The cancellation uses the same linear penalty for both compositions. An excess nonlinear in v changes the result.

The [interval calculation](dry.py) verifies the two sides in the wrong order with strict slack at each tested M. A smaller ceiling implies the tested ceiling and is excluded too. The right side increases with b for M>1. It is a ratio of positive integrals on [a,b] whose integrand ratio is proportional to [v/(1−v)]^(1−1/M), increasing. Use the largest b and subdivide a. The binary support is taken at a fixed rational composition. For SP, gᴱRT in the dimensionless convention is x(1−x)(955+2718x) J/mol with x the NaF fraction. Both binary partials are cross-checked against the original software. [Results](../results/dry.csv).

## Partial replacement of the binary calculation

Instead of the entire binary, one may assume two-pure-solid coexistence for the NaF–CsF binary at a temperature at least T_e, with relevant partial mixing enthalpies bounded below by −B during cooling. The binary liquid residuals at coexistence vanish. At the same composition at T<T_e they are at least

    d(T)−d(T_e)−B (1/T−1/T_e)/R,

where d is the pure fusion free energy over RT. Positivity of the effective transfer enthalpy makes the use of a lower T_e conservative. Use the stated standard-state range through 905 K. For [compiled entry 3877](../../../mathematical-thermodynamics/overlap36/inputs/phases.csv) interpreted as 891.15±10 K and B=10 kJ/mol, M>1.85 survives. The comparable 883 K report from [Dixon Table 3](https://www.osti.gov/servlets/purl/3028744#page=12) gives M>1.71 using 873 K. For B=5 kJ/mol these bounds increase to 2.25 and 2.05 respectively. The ±10 K is a tolerance, not a measured width. Alternate binary temperature assumptions and the earlier lower plot points retain their existing status.
