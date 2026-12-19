# Cycle 11 | A better reconstruction can preserve the wrong physics

[Design](../cycles10-12-plan/PLAN.md) · [Implementation](moments.py) · [Binary and descendant results](results/affected.csv) · [Full scores](results/scores.csv)

For each parent let L and J be endpoint excess partial potentials of the absent components, and B four times equimolar excess Gibbs energy. Algebraic integration of the two weighted curvature moments gives

    gᴱ = x(1−x)[(1−x)L+xJ+4x(1−x)(B−(L+J)/2)].

Drop the last term for two moments. M retains the molecular temperature dependence, A transports only value and enthalpy at the mean pure melting point, S uses project SP. A and S give zero excess Cp for the replacement. We take the endpoint limits of the parent functions exactly. They are not experimental endpoint activities. No independent dilution limits were established for these systems. The S3 control reconstructs the quadratic SP coefficient algebraically. It is not new evidence of predictive accuracy.

## Results and stopping decision

| Binary RMS K | Study 38 | M2 | M3 | S2 | S3 |
|---|---:|---:|---:|---:|---:|
| LiF–RbF | 28.03 | 28.18 | 28.60 | 40.48 | 8.33 |
| LiCl–CsCl | 19.25 | 19.22 | 18.83 | 15.30 | 7.77 |
| NaF–CsF, set aside from choice | 17.14 | 17.56 | 17.18 | 15.30 | 15.30 |

LiF–RbF mean absolute Li partial potential difference from the molecular parent falls from 188.53 to 23.78 J/mol from M2 to M3 [at the ten original feeds](results/projection.csv). Temperature RMS slightly worsens. S2 loses the interior response and increases the binary peak to 100.19 K. The apparent equimolar Cp is 73.17 for M, 67.40 for A and S against 79.36 ± 3.39 J/(mol K). All miss. The [historical upper points](results/archive.csv) favor Study 38 over SP on ORNL-1170 (12.60 versus 31.66 K RMS) and reverse the ranking on ORNL-2548 (29.85 versus 10.13 K). Replot sources are correlated. See [earlier audit](../cycle2/ARCHIVE.md).

NaCl–RbCl [five finite activity windows](results/activity_windows.csv) from six redrawn symbols give mean factors from 0.236 to 1.769. M3 gives 1.057–1.113. S3 reproduces the redrawn heat curve closely under the archived unit interpretation but still misses the activity variation. The [unit and digitization caveats](../cycle3/CHLORIDE.md) prevent treating those marks as independent calorimetry. No wiggle was fitted.

On the shared five-choice core, one common two/three-moment rule and a thermal continuation choice give at most eight decisions including the A reference convention. M3 gives 17.91 K pooled RMS and 108.98 K peak. Individual system replacements on the archived tree are diagnostics. The [guarded diagnostic pool](results/held.csv) selects the NaF–KF S2 replacement on system folds. The source-withheld peak stays at 60.31 K and system RMS increases to 18.04 K. This replacement loses two slope signs and adds two within-phase turns [as before](results/shape_counts.csv). No promotion.

## Stability result

[Continuous-temperature construction](certify.py) and [bounds](results/intervals.csv) for 90 pair/law combinations. The only non-affine term in gᴱ/T versus 1/T is x(1−x) times a common molecular contribution with nonnegative Cp. Its second inverse-temperature derivative is −T²Cp. Consequently Γ=1+[x(1−x)/R] ∂²(gᴱ/T)/∂x² is convex in inverse temperature. On each interval the tangent at one end is a lower bound. This affine lower bound attains its minimum over the interval at an endpoint. Minimize each resulting composition polynomial at endpoints and all real stationary points. The smallest lower estimate is 0.3413 over 450–1500 K. Polynomial roots are numerical, without directed interval arithmetic. Thus the positive exponential fallback was unnecessary. This statement does not imply global multicomponent stability.

## Focused checks

[Raw predictions](results/temperatures.csv) at LiF–RbF 432, 433 and 434 have signed errors −42.78, −47.81 and −48.63 K for Study 38 and −43.21, −48.54 and −49.66 K for M3. LiCl–CsCl 8 changes from +53.49 to +52.65 K. A third constraint at equimolar composition fails to remedy the Li-rich branch. The most useful missing constraint is a finite Li activity contrast across the Li-rich feeds with temperature dependence from partial enthalpy. An endpoint value derived from the same molecular parent supplies no independent constraint there.

For the final comparison use [reserved folds](results/reserved_folds.csv) and their [summary](results/reserved.csv). The earlier held.csv omitted specific NaF–CsF replacements but still included the binary rows in some training partitions. We repeated the selection with all 33 of these rows removed from every training partition. The guarded compact pool retains Study 38 throughout. The diagnostic system and source conclusions above are unchanged. The NaF–KF substitution moves 751 from −60.31 to −49.88 K while 15 moves from +24.85 to +35.51 K. The predicted separation actually shrinks from 11.31 K to 11.08 K. This is a shared temperature shift.
