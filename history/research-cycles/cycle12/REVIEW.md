# Cycle 12 | Does closing a contact loop change the phase boundary?

[Fixed design](PLAN.md) · [Thermodynamic model](loops.py) · [Independent challenges](challenge.py) · [All scores](results/scores.csv)

**Decision** — Reject the proposed correction at the inherited scales. All 24 combinations leave a positive 15→751 gap and positive 524 hot drive. The most informative result is a bound on the size of the ring contribution at fixed composition. A second finding is a liquid instability that a broad random grid missed.

## Molecular hypothesis and calculation

One effective cation site represents one neutral formula unit. Contacts are mediated by the common halide. A is the elastic mismatch proxy, Bᵢⱼ=6pᵢⱼ/[1−(βᵢ+βⱼ)/2] uses the inherited induction and polarizability descriptors. The net proxy is (A−B)/6, with −B/6 and A/6 as separate sign controls, all in J/mol. These proxies test sensitivity. There is no independent measurement of a loop abundance or per-contact energy here. A ring is an abstract graph, and no observation of molecular geometry is inferred.

For a word on n labeled sites, N counts each species and E sums its n edge energies including closure. Enumerate every word at n=3 and 4. With η dimensionless, set Z=Σ exp(N·η−E/RT). The per-site function at composition x is RT times the supremum of x·η−log(Z)/n. The optimizing field gives ⟨N⟩/n=x. Fix one field to remove gauge freedom. In those coordinates the gradient is RTη up to a constant and the tangent Hessian is RT times the inverse of cov(N)/n. Enthalpy is ⟨E⟩/n and Cp uses the residual variance of E after linear projection on N, divided by nRT². This projection accounts for re-equilibration of the fields.

For the infinite chain set Kᵢⱼ=exp(−εᵢⱼ/RT) and solve P=diag(b) K diag(b) with row sums x. The field 2 log b−log x normalizes the leading transfer eigenvalue to one. With D=diag(x)+P the Hessian is RT[2D⁻¹−diag(1/x)]. The chain enthalpy is ΣPᵢⱼεᵢⱼ. Put eᵢ=ΣⱼPᵢⱼεᵢⱼ. Then RT²Cp=ΣPᵢⱼεᵢⱼ²−2eᵀD⁻¹e. Both graphs use one effective edge per site.

Subtract chain from ring to get Δ. Remove Σᵢ<ⱼ xᵢxⱼ Δᵢⱼ(u)/[u(1−u)] using the binary fields recalculated at u. This leaves binary surfaces unchanged. The five inherited core choices plus length, energy, sharing, extension and unit density give ten choices under the stated convention. All Study 38 additions are outside that budget. Their purpose is to isolate the incremental effect on a stronger parent.

## Why the effect is small

At either field form the symmetric transfer matrix with elements Kᵢⱼ exp[(ηᵢ+ηⱼ)/2]. At a common field the ring objective minus chain objective is

    δ(η) = −(RT/n) log[1 + Σⱼ>1 (λⱼ/λ₁)ⁿ].

Evaluating each objective at the other's optimum gives δ(η_chain) ≤ Δ ≤ δ(η_ring). Thus for weak secondary eigenvalues the scalar difference decays rapidly with loop length. This bound precedes binary subtraction. It gives no direct bound on derivatives. We checked the derivatives separately.

[Computed spectra](results/spectrum.csv) for the net energy at 15 and 751 give maximum absolute secondary ratios below 0.064 at all three comparison states. At 751 the triangle Δ is −0.5495 J/mol and the square Δ is −0.0246 J/mol. After binary subtraction the triangle changes the NaF partial potential by +0.4341 J/mol at 751 and +0.4261 at 15, both at 937.67 K. Their difference is only 0.0081 J/mol. The fixed-Q requirement is over 1863 J/mol. Including the change in Q slightly worsens the gap. At 524 the ratio is below 0.019. Even the strongest improvement to the 15→751 gap among distance-based Study 38 variants is 0.00751 J/(mol K), under 0.4% of the missing contrast.

[Pretests](results/pretest.csv) also reuse the fixed degree-five cycle 6 weights. This is a diagnostic weighted sum of solid drives and negative curvatures. It remains positive throughout. The old polynomial cancellation itself does not apply to a nonpolynomial ring. The direct hot drive at 524 remains above 1208 J/mol for the Study 38 distance variants. Across all variants the smallest error there is +60.11 K, or +60.25 K with the [collective solid](results/alternative.csv). Temperature roots alone cannot establish a eutectic assemblage or its phase fractions.

## Tests that changed the decision

- [Identical species](results/clone.csv). Split Li into two labels at fixed total fraction in Li–K–Cs halides. Half-sharing changes a partial potential by as much as 1917 J/mol under the induction proxy and 10.03 J/mol under the net proxy. Distance weighting keeps this difference below 2×10⁻¹¹ J/mol. This check applies to the added term. The code also checks independent sites, pure and binary limits, trace identity and edge populations.
- [Stability](results/stability.csv) and [derivatives](results/derivatives.csv). Each variant has 384 sampled compositions and temperatures across the two halides, plus permutation and vanishing-component checks. All distance variants pass that grid. At the actual compositions, the induction-only square produces a negative eigenvalue at LiF–KF–CsF 741 on **both** parents.
- [Mass-balanced split tests](results/splits.csv). For the controls and distance variants we checked the maximum solid drive at each of 89 multicomponent roots, pure liquid planes, and equal amounts at x±h along the softest direction at both reported and calculated temperatures. At 741 the diagnostic square has normalized curvature −0.788 at 680.32 K and −0.440 at 695.17 K. A 10% maximum relative displacement raises G by 19.87 and 20.51 J/mol. Shrinking to 1% lowers G by 0.172 and 0.093 J/mol. A 0.1% split confirms the local sign. This refutes homogeneous stability for that candidate. It supplies no evidence of actual liquid demixing. Positive sampled tests cannot exclude remote supporting planes.
- [Shapes](results/shape_counts.csv). The net distance loops on Study 38 retain 43/45 resolved slopes, 2/3 bends and two within-phase turns. Elastic-only variants recover the third bend but reduce strict passes on the 70 digitized points from 33 to 28. The identity-failing half-sharing cases were scored on temperatures but excluded from these curves and selection.
- [Pressure](results/vapor.csv) at 900 K remains about 0.725 Pa for the net Study 38 loops against 0.520 ± 0.018 Pa with the piecewise reference. On the core it is 1.216 Pa. The [thermal and EMF checks](results/thermal.csv) are binary and unchanged by construction. There is no independent caloric validation of the new multicomponent term.
- [Withholding](results/reserved.csv) with all 33 NaF–CsF rows excluded from every training partition retains Study 38 across all compact choices and folds. In the separate over-budget pool, error-only screening often selects the unstable induction square. Guarded system withholding gives 18.28 K equal-system RMS and source withholding gives 18.17 K versus 17.97 K for Study 38. Screening based on error alone misses the instability.

Stop here with this contact scale. Retain the spectral test and the multiscale liquid split test for future proposals.
