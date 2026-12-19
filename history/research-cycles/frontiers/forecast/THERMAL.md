# Three independent ways to challenge the neutral interpretation of the 95% electrode

[Cell and assumptions](EMF.md) · [Stability alone](ABSOLUTE.md) · [Calorimetry calculation](transport_heat.py) · [Temperature chord](thermal_chord.py)

The absolute 913.15 K smoothness test in [ABSOLUTE](ABSOLUTE.md) needs no other measurement. Below are two distinct ways to bring in final melting at another temperature without assuming the partial enthalpy is given. All conclusions are conditional. The critical comparison uses archived item 157, a historical dot in [SP Fig. 12](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=13). Its location, calibration, equilibrium interpretation and the possibility of systematics in the voltage and pure reference matter.

Let x denote LiCl fraction here. Let D(x,T)=−ln a_LiCl, decreasing in x. Take A the upper temperature for complete melting, E=913.15 K and U=1070.51 K. At the actual melting feed x, D(x,A)≥ΔG_fus(A)/(RA) because pure LiCl solid must be unfavorable. The most permissive electrode fraction is x_e=.95+Δ_e. At E, transport this lower limit in composition by subtracting **at most**

    M max[0, ln(x_e/x_min)],

using the relative curvature ceiling M along that short interval. For x_min≥x_e no ceiling is needed. This follows by integrating −D′≤M/x. This term always reduces the exclusion margin.

## Integrate an independent high-temperature partial-heat bound

At U use the [three-drop contrast](DROP.md) W=−E_P H″/2. Since H(1)=0,

    H̄_Li(x) = H(x)+(1−x)H′(x) = −∫_x^1 (1−s) H″(s) ds.

Dividing by (1−x)² gives the same triangular average, now with knots x,x,1. This triangle lies entirely to the right of the three feeds. Their transport distance is exactly the centroid difference Δ=(2x+1−a−b−c)/3. For |H‴|≤K a lower bound follows,

    H̄_Li(x,U) ≥ (1−x)² [W_min−K Δ/2].

For fixed x and knots this is sharp with H‴=K, adjusting its quadratic mode. When x is uncertain use x_min, and add the independent assay radius of the three drops to Δ while moving W to its worst case. The product giving the adverse magnitude is decreasing in x because Δ>(1−x)/3. Assume |∂²Cpᴱ/∂x²|≤C at every intermediate T over the terminal segment, which makes the partial excess capacity at most (1−x)² C/2. Then the inverse-temperature average partial enthalpy between A and E is at least the previous floor minus this capacity limit times

    U − ln(E/A)/(1/A−1/E).

Apply [Gibbs–Helmholtz](EMF.md), then the composition allowance above. [Full table](../results/forecast/transport_heat.csv) includes 4500 scenarios. K and C are stated stress scales. No measurements establish them as upper limits.

**Example.** At ±3 pixels and 10 K for item 157, no assay error on those two feeds, allow independent ±.005 errors on each calorimeter feed and 100 J/mol extra adverse W contrast. With K=100 kJ/mol and C=240 J/(mol K), the partial lower limit at U is −104.52 J/mol. Its inverse-temperature average is ≥−156.17 J/mol. In the f=.8, o=.07 mV scenario, agreement requires an average at most −908.20 J/mol, leaving .295 mV of excess voltage magnitude. To remove this restriction by changing only one assumption requires an upper partial Cpᴱ limit ≥4.507 J/(mol K), K above about 1.51 MJ/mol, or a downward change of just **34 J/mol in the pure fusion Gibbs energy** at A. A .5 mV allowance also loses the restriction. The latter two are small enough to make deferring physical attribution important. The small 156 J/mol limit controls the adverse sign only.

## A temperature chord needing no enthalpy or drop measurement

As a function of y=1/T, D′=−H̄_mix/R and D″=T² C̄pᴱ/R. If C̄pᴱ≤c between A and U, D−(c/R) ln T is concave in y. With p=(1/E−1/U)/(1/A−1/U),

    D(x,E) ≥ p D(x,A)+(1−p)D(x,U) − (c/R)[p ln A+(1−p)ln U−ln E].

Use D(x,U)≥0 from stability or ≥B(1−x_max,L) from the [sharp envelope](ABSOLUTE.md). Different possible compositions of the hot point are handled by x_max at U and x_min for the comparison at E. No constant mixing enthalpy, liquid heat measurements, or smoothness at E is required. The partial capacity is for mixing, so nonnegative total heat capacity alone does not prove an upper bound.

For f=.8, o=.07, no assay or standard shifts and 10 K on the historical point, the minimum possible upper partial Cpᴱ in J/(mol K) is bounded below as follows, rounded down. Dashes mean no positive requirement from this test.

| Combined px | Stability only at U | L=400 at U | L=100 at U | L=24 at U |
|---:|---:|---:|---:|---:|
| 0 | 10.05 | 18.87 | 24.66 | 28.74 |
| 2 | — | 8.59 | 13.93 | 17.57 |
| 3 | — | 2.88 | 7.98 | 11.40 |

The [extended table](../results/forecast/thermal_chord.csv) also varies U and the pure standard and uses the composition allowance on order reversal. These three approaches share the voltage interpretation. Their numerical agreement about the direction does not validate that interpretation. [A more discriminating observable](DESIGN.md) avoids an unknown common electrical potential.
