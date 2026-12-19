# A close pair of thermal arrests and a missing crystal

## Observations and competing phase lists

[Figure 11 of Ortner et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6733704/figure/F11/) places β-CsLiCl₂ next to LiCl at the eutectic at 606 K and indicates two forms of Cs₃Li₂Cl₅. The [article](https://doi.org/10.1002/ejic.201900774) combines structural evidence, calculations, thermal decomposition of a hydrate and earlier phase diagrams. The [prior study](https://doi.org/10.1002/chem.201103162) is relevant to the lower compounds. This picture concerns competing phase assignments. It supplies neither a statistically calibrated liquidus nor calorimetric formation energies for every solid. Its quoted 860 K at x(LiCl)=.4 disagrees with the plotted value near 650 K. The plotted transition of the pure CsCl solid at 719 K differs from the fixed reference at 743.07 K. At the low side some compounds can decompose without melting. Read neither diagram as a full set of independent liquid data.

The [source details and digitization](../binary/PLAN.md) give x=(horizontal pixel−137.5)/644. Use the labelled temperatures. The two initial readings at 632 and 630 K were 466 and 477 pixels, corresponding to x=.51009 and .52717. Another reading based on the centers of the dark lines gives 468 and 478. The result is sensitive to the plotting. At the 606 K eutectic either read x=.57842 from the plot or require a tie with pure LiCl in each fixed liquid. At 647 K a tie with pure CsCl gives x=.42358 for Study 38 and .44714 for project SP. At 606 K the pure LiCl tie gives x=.57064 and .58983 respectively. [Terminal calculations](../results/solids/terminals.csv).

## Nonlinear solid test

Measure formation Gibbs S relative to the pure liquids per mole of salt formula units at fixed composition y=.4. If the reference liquid minus solid heat capacity is ≤K, then S−K T log(T/T₀) is concave. A stable hull among several solids at that y also satisfies the inequality given the same ceiling, since the lower envelope of concave functions is concave. One can also take the hull over compositions of coexisting solids that average to y. Write F(T) for (y,1−y) dotted into the liquid tangent in J/mol at each indicated contact. At U=632 and P=630 K, assume a crystal at y is in equilibrium with liquid, so S=F. At E=606 K the eutectic tangent requires S≥F. With r=(U−P)/(P−E), the necessary inequality is

    F(U)−F(P) + r[F(E)−F(P)] ≤ K [φ(U,P)+r φ(E,P)]
    φ(t,u) = t log(t/u) − (t−u).

This is simply the slope test of a concave function on E,P,U. The coefficient on K is only .04176 K. Do not interpret the small difference as a measured capacity.

| Eutectic from pure LiCl, initial plot reading | Required K (J/mol/K) | Violation at K=100 (J/mol) | Separation in T needed if other inputs fixed |
|---|---:|---:|---:|
| Study 38 | 1683 | 66.13 | 6.09 K |
| SP | 1493 | 58.16 | 4.27 K |

The final column varies U alone and reports the first numerical equality near these inputs. The alternative central reading still requires 1536 and 1330 J/mol/K. The scale K=100 exceeds the pure liquid values of 65 and 77 J/mol/K tabulated at melting ([LiCl](https://janaf.nist.gov/tables/Cl-043.html), [CsCl](https://janaf.nist.gov/tables/Cl-007.html)). Extrapolating a uniform ceiling is an assumption. A four-pixel change of each initial reading toward the other eliminates the violation for both. The model cannot assign the signals automatically. [Computations](lc.py) · [Stress and results](../results/solids/diagram_heat.csv).

## Direct reconstruction

As a separate diagnostic replace the inherited intermediate by y=.4 and y=.5 phases. Anchor each linear formation between adjacent tangents on which it must be active. The y=.5 phase touches at E,P. The y=.4 phase touches at P and 647 K. The resolved variant splits this into two y=.4 phases touching at P,U and U,647. Four and six independent solid inputs are respectively E,P,647,x(P) plus U,x(U). The liquid coefficients remain unchanged. For each predicted contact test positive reaction amounts, ordering of concentrations, all competing drives and positive local transfer heats. At the upper peritectic the liquid fraction to form the .4 compound is .4/x(H). At the lower one it is .1/[x(P)−.4] to form the equimolar phase. At a polymorphic tie the two solids coincide in composition. The higher-temperature phase must have higher enthalpy. Older alternatives use 655.15 K and temperatures and compositions motivated by [Table 3 and calculated invariants](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=14). These are scenarios, with no assumption that all choices represent the same source.

Two of 29 Study 38 and eight of 29 SP alternatives pass those local tests. The initial split fails for both. The nominal lower form already exceeds saturation by 844 and 748 J/mol at the 606 K feed. For SP, the alternative U=635 with other inputs unchanged passes and gives a polymorph heat of .317 kJ/mol. This is an example of sensitivity. For the initial unsplit version Study 38 fails at 606 K by 190 J/mol. SP passes there. Sampled liquidus sequences for the cases passing local checks have one crossing and the intended phase order. Scans use 99 compositions plus points ±.0001 around contacts and 10 K brackets. They do not certify global stability. The exercise omits the additional low-temperature phases and possible solid solutions, and does not resolve the pure transition mismatch.

| Liquid and solids | 25 replot RMS / max K | Strict count | RMS / max including id 8 |
|---|---:|---:|---:|
| Study 38, common | 16.46 / 31.28 | 12 | 19.25 / 53.49 |
| SP, common | 4.50 / 9.46 | 25 | 7.77 / 32.59 |
| SP, unsplit initial | 5.48 / 13.08 | 24 | 8.35 / 32.59 |
| SP, split with 635 K | 5.48 / 13.09 | 24 | 8.35 / 32.59 |

The underlying 25 Dergunov points helped determine SP. The 579.15 K record at x=.595 remains in the score. A **pure LiCl** drive alone forces 611.74 K or higher for SP and 632.64 K or higher for Study 38. Adding a solid cannot reduce that floor. [Three-feed curvature test](../binary/TRIPLE.md) · [Reconstruction](revise.py) · [Inputs](../results/solids/solid_inputs.csv) · [Contacts](../results/solids/contact_points.csv) · [Curves](../results/solids/solid_curve.csv) · [All scores including two descendants](../results/solids/solid_scores.csv).
