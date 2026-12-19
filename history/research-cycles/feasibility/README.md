# Can a stable liquid explain the NaF–KF–CsF temperatures?

**Yes, if the mathematical form is unrestricted.** A twice continuously differentiable Gibbs function gives all 20 nominal temperatures within 10 K, keeps the three binary liquids and pure salts unchanged, and retains the Study 38 mixing enthalpy and heat capacity. It uses a separate local construction for each record. This establishes mathematical compatibility under stated assumptions. It fails our requirements for a concise molecular model and for credible curve shapes.

[Mechanism background](../collective/PHYSICS.md) · [Derivation](METHOD.md) · [Numerical comparison](results/metrics.csv) · [Figure PDF](results/comparison.pdf) · [Replay](replay.sh)

![The seven-record example on the first isopleth and errors on the other 13 points](results/comparison.png)

## How the result changes the research decision

The earlier negative results excluded specific forms of the Gibbs function. They did not prove a contradiction in this ternary. The new result establishes that distinction constructively. The difficulty is producing the large, directional composition response with a small set of physical inputs. **Keep Study 38 as the research reference.**

Under the existing solids, nominal composition and Study 38 thermal continuation, a liquid satisfying record 751 must have the following peak curvature somewhere on at least one composition path at 937.67 K. The units are multiples of the ideal mixing curvature in the same direction. The ±5 kJ/mol column allows that much change to every partial mixing enthalpy along the temperature interval, as a sensitivity scenario.

| Possible last crystal at 751 | Limiting comparison | Required peak | Allow ±5 kJ/mol |
|---|---:|---:|---:|
| NaF | 15 | >5.32 | >4.24 |
| K-rich (Na,K)F | 752 | >26.39 | >21.74 |
| Cs-rich (K,Cs)F | 15 | >45.82 | >34.60 |

These are necessary lower bounds. They allow different crystals at different feeds and cover continuous solid composition intervals. The kinetic event assignment remains uncertain. If NaF is last, the original two-feed argument applies. The other two branches require much stronger changes. See [phase bounds](results/phase_bounds.csv) and the [finite tangent-plane screen](results/finite.csv). Omitting 15 drops the seven-point screen's relaxed NaF requirement from 5.32 to 1.00. This illustrates how much rests on linking a reported invariant to a replot.

**A new constraint also requires softness.** Require the three crystals to coexist at the reported 851.2 K and preserve the Study 38 KF–CsF binary. Under the same thermal continuation the largest relative curvature must exceed 6.05 toward 751, while some relative curvature toward a binary mixture must be at most 0.508. The resulting spread exceeds **11.9-fold** at one temperature, across different compositions and directions. This is not a condition number at a single point. Using the project SP thermal and binary inputs gives a spread above 15.0. [Temperature sensitivity and solid fractions](results/edge.csv) include limiting cases at both ends of the target window. None of these curvature values is a measured molecular property.

## The transfer test

The first construction used only the seven records from cycle 10, IDs 15 and 749–754. Then I applied it unchanged to the remaining 13 in this ternary. Finally I repeated the mathematical construction allowing all 20 records. The second construction consumes the comparison data. Both are existence tests with many free tangent values. They are ineligible as candidates under the ten-choice rule.

| Equation and evaluation | n | RMS K | Largest absolute error K | Strict passes |
|---|---:|---:|---:|---:|
| Study 38, original seven | 7 | 28.09 | 60.31 | 4 |
| Seven-record construction, original seven | 7 | 7.09 | 9.14 | 7 |
| Study 38, remaining 13 | 13 | 21.32 | 29.17 | 3 |
| Project SP, remaining 13 | 13 | 15.85 | 25.70 | 6 |
| Seven-record construction, remaining 13 | 13 | 46.46 | 74.10 | 2 |
| Study 38, whole ternary | 20 | 23.91 | 60.31 | 7 |
| Project SP, whole ternary | 20 | 22.23 | 57.89 | 6 |
| Twenty-record construction, all used | 20 | 8.04 | 9.46 | 20 |

The seven-point construction misses record 759 by −74.10 K. The test is retrospective and shares provenance across cuts. The [20 roots](results/roots20.csv), [seven roots](results/roots.csv) and [all comparisons](results/transfer.csv) are kept separate. None of these 20 records has a reported experimental width in the project ledger. Coverage within experimental uncertainty cannot be calculated.

## How much of the odd shape is forced?

* On the KF/CsF = 0.382 cut, records 749 and 750 increase by 23.897 K. Even with opposite 10 K errors, the curve has to rise by more than 3.897 K. The reported eutectic then lies 47.45 K below 750. Its KF/CsF ratio is 0.381818, slightly off the cut. The path bound at the exact cut composition at 24 mol% NaF shows that avoiding a subsequent drop would require a peak above **350 times ideal** with the inherited thermal response. The final rise to 751 is consequently also required for moderate curvature.
* The above conclusion depends on very precise readings. Shifting the two plot markers by two vertical pixels in opposite directions removes the forced first rise. A hypothetical shift of 0.005 in two eutectic mole fractions in opposite directions lowers the smallest sampled bound against avoiding the drop to 4.33 at the same cut ratio. These are separate stresses. No probability or experimental uncertainty is assigned. [Scenarios](results/shape.csv)
* In the [first construction](results/curves.csv) there is also a shallow minimum near 19.50 mol% and a maximum near 20.18 mol% NaF within the same Cs-rich branch. Its sampled peak relative curvature is 79.7. The [20-point version](results/curves20.csv) reaches 471.6 on cut 10a and develops extra turns on cut 10b, including an 8 K step over 0.05 mole percentage points outside the measured 10b span. Thermodynamic stability permits this behavior. The data do not justify it. These sampled peaks are properties of examples, not required minimum peaks.

## What to do next

1. **Prioritize the original readings and the last crystal.** Recover the thermal traces and composition basis behind 749–751, especially 750, alongside the eutectic assay. The [source audit](../collective/SOURCES.md) and [event map](../cycle1/results/event_map.csv) distinguish the published eutectic from the upper plot markers. Calculated phase labels cannot validate an experimental assignment.
2. **Use the shape of the required response to screen physics.** A mechanism must produce a sharp rise in the neutral NaF chemical potential along one direction and reduced curvature along another. Test a shared coordination constraint plus a relaxing strain against both requirements. A mechanism that changes the transfer enthalpy must recompute these bounds. Preserve the binary surfaces. Require independent evidence before introducing a new solid.
3. **Test transfer before accepting any improvement.** Withhold entire cuts and source families. Reject sharp within-phase turns unsupported by data. Keep the strict threshold, RMS, worst case and stability tests. Neither construction is a prediction for an unmeasured salt.

The [frozen 391-row benchmark](../CYCLES1012.md) stays at 15.16 K RMS, 17.97 K equal-system RMS, 60.31 K peak and 245 strict passes for Study 38. The 29 source-qualified points remain a separate diagnostic. The LiF–CsF contradiction at 108/120 and the first versus final melting question at 524 are unaffected. The study uses existing project inputs with no new molecular simulations.

## Reproduction

From this directory in the existing project environment run the following. The scripts need the earlier model code, a C++17 compiler, NumPy, SciPy, pandas, mpmath and Matplotlib.

~~~sh
sha256sum --quiet -c MANIFEST.sha256
bash replay.sh
~~~

The replay repeats the interval calculation, analytic bounds, linear feasibility problems, root solutions, split tests and plots. Linear programs can return different feasible tangents with different solver versions. The archived planes, strict inequalities and regenerated curves are available for inspection.
