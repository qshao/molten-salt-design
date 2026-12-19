# Cycle 7 | Curvature is useful locally

[Plan](PLAN.md) · [Full scores](results/scores.csv) · [Affected systems only](results/affected.csv) · [Shape](results/shape_counts.csv) · [Transfer](results/held.csv)

For x the fraction of the smaller cation and y=T₀/T, interpolate log Γ/[x(1−x)] linearly in x at 1/3 and 2/3. At each node E continues log Γ linearly in y and L continues Γ linearly before taking its log. The value and slope at y=1 come from the frozen molecular (M) or assessment (S) curve. The inverse-temperature slopes use centered differences with step 10⁻⁵. For F=RT(Γ−1)/[x(1−x)] integrate the excess curvature with zero endpoint values. With L₀=∫₀¹ z F(xz) dz and J₀=∫₀¹ z F(1−(1−x)z) dz, the Muggianu binary coefficient gᴱ/[x(1−x)] equals −xL₀−(1−x)J₀. Its first derivative is L₀−J₀. The same linear integral of the thermal derivatives gives H and Cp. [Quadrature checks](results/anchors.csv) at 16 and 48 nodes agreed within 10⁻⁸ in the reported units. All evaluated states showed positive sampled curvature. Positivity in a binary follows from the exponential where the node continuation is defined. Multicomponent stability still needs testing.

| Substitution | Binary RMS before → after, K | Affected higher RMS before → after, K | Full peak K |
|---|---:|---:|---:|
| LiCl–CsCl SL | 19.25 → 14.00 | 17.24 → 14.04 | 60.31 |
| LiF–RbF SL | 28.03 → 36.47 | 28.94 → 20.12 | 60.31 |
| NaF–KF SL | 8.79 → 5.45 | 25.09 → 23.90 | 59.62 |

The SL diagnostic on LiCl–CsCl drops record 8 from +53.49 to +32.37 K. Direct assessment still gives 7.77 K binary RMS. The full NaF–KF change loses two slope signs (41/45) and doubles within-phase turns from two to four. The guarded diagnostic selector retains a 60.31 K maximum when withholding source or halide. The compact all-ME replacement on the five-choice core is markedly worse at 23.98 K RMS and 112.42 K peak. Single-system swaps are over-budget diagnostics on the historic tree. No candidate advances.

[After seeing the LiF–RbF failure](results/regions.csv), integrating the SL minus SP curvature over each third isolated the discrepancy. At 432, 433 and 434, the Li-rich third alone contributes −1257, −1230 and −1163 J/mol respectively to the Li chemical potential difference. Those are model differences at the recorded T. Neither predecessor is ground truth. The [apparent Cp](results/thermal.csv) at equimolar LiF–RbF is 67.33 for SL, 67.40 for SP, and 73.17 for Study 38 versus 79.36 ± 3.39 J/mol/K. None passes. No phase-derived conversion should be interpreted as a measured thermal law.
