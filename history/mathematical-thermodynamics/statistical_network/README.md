# Statistical Gibbs networks for molten fluorides

Study 29 · 16 December 2026 · [Report](report.pdf) · [Derivations](theory.md) · [Reproduction package](../statistical_network_study.zip)

## Decision

Keep the frozen trace model as the working comparison. None of the new laws improves both typical and worst performance across all tests. Mean-conserving strain improves the seven reported invariant temperatures to 5.16 K RMS and 8.19 K maximum, yet the same model reaches 86.55 K maximum on the 70 upper symbols even with the S5 interpretation.

A more transferable result is the [cycle inequality](results/cycle.csv). If the liquid at LiF/KF/CsF = 45.5/30.0/24.5 mol% is stable by 666.2 K, all tested fixed-weight mixtures fail the assumption that the low-Cs FLiNaK bath remains all solid through 659.15 K. This uses 29,991 liquid vertices and 33 crystal/reference combinations containing LiCsF₂. No gas convention is required. The lower 651.75 K estimate from a different experiment is not excluded by this cycle. The [insertion argument](results/insertion.csv) reaches infinitely many related local laws under additional assumptions. Neither proof establishes which experimental event is first melting.

## Rebuild offline

Keep the sibling study directories in their original layout. From the extracted root verify checksums with **sha256sum --check --quiet SHA256SUMS** before rebuilding. Run the commands below from the statistical_network directory. Python 3.13 and the packages in requirements.txt were used. The PDF requires pdflatex, Latin Modern, microtype and standard LaTeX packages.

~~~sh
python -m pip install -r requirements.txt
bash reproduce.sh
~~~

For numerical tables and tests only use **bash reproduce.sh --numbers**. Use **bash reproduce.sh --no-tex** to include the three vector plots. For checks of existing results use **python -m unittest -v test29**. Assertions must be enabled. **python bundle.py** builds the sibling ZIP with a checksum manifest. Fonts, libraries or BLAS changes may alter PDF bytes or numerical rounding. No original source downloads are needed for computation. The parent directories provide fixed inputs and functions and can be left untouched.

## Reading the outputs

All tables are under [results](results/). L, N, K, C mean LiF, NaF, KF and CsF. Temperatures use K, pressure Pa, molar energies J/mol and heat capacities J/mol/K except for external heat and gravimetric results in J/g/K or J/g. Residuals are calculation minus observation. “Peak” in an error table means maximum absolute error. Width-normalized values are working scales. They include heterogeneous experimental, digitization and reference contributions. No independence or identical confidence coverage is assumed.

| Question | Files |
|---|---|
| Which functions were tested? | [nodes29.py](nodes29.py), [controls29.py](controls29.py), [theory.md](theory.md) |
| How do alternatives compare? | [score](results/score.csv), [thermal](results/thermal.csv), [heats](results/heats.csv), [external](results/external.csv), [binary](results/binary.csv), [by source](results/by_source.csv) |
| How does the published assessment compare? | [KF–CsF](results/KC.csv), [invariants](results/invariants.csv), [matched records](results/matched.csv), [published events](results/published_events.csv), [upper curves](results/compare.csv), [Dixon readings](results/dixon_curve.csv) |
| Which event types are being compared? | [ties](results/ties.csv), [contacts](results/contacts.csv), [panels](results/panels.csv), [events](results/events.csv), [phase fractions](results/melt.csv) |
| Which cases fail? | [shape](results/shape.csv), [441-case summary](results/robust.csv), [individual cases](results/paths.csv) |
| Can a fixed convex mixture work? | [bounds](results/separation.csv), [weights](results/weights.csv), [vertices](results/vertices.csv), [joined](results/joined.csv), [joined weights](results/joined_weights.csv) |
| How do gas and solid choices matter? | [gas](results/gas_stress.csv), [solids](results/solid_stress.csv), [phase endpoints](results/endpoints.csv), [cycle details](results/cycle_detail.csv) |
| Which assumptions would have to change? | [budgets](results/budgets.csv), [composition shifts](results/face.csv), [cycle](results/cycle.csv), [insertion](results/insertion.csv) |

The model name **fixed** means the frozen shell probabilities of the parent **trace** model, including its temperature-dependent Li–K ordering. The **fixed** crystal choice means the historical compound standard without the carried shift. These two columns describe different choices. **free** and **conserve** allow equilibration without and with a mean count constraint. The strain suffix activates one elastic channel. **SP** is the historical binary expansion with a chosen multicomponent continuation. **RK** and **MQ** use the same nine equimolar inputs. **D9** is the published exchange-energy check on the KF–CsF binary. Only the published tabulations and native plot readings are labeled Dixon in the results.

## Evidence and digitization

- [Parent source ledger](../entropy_transfer/sources.md) and [earlier calorimetry ledger](../consistency_limits/sources.md) document sources, extraction, scales and provenance. The earlier [mathematical audit](../entropy_transfer/proof.md) and [archived uncertainty paths](../framework/sharing.py) define the fixed background. The comparison is retrospective. Many inputs overlap historical assessments.
- [Sangster and Pelton](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=7), pp. 514–518 and Appendix A2, provide the binary polynomials and historical phase functions. [Pelton et al.](https://www.crct.polymtl.ca/courses/17-MQM-1.pdf) define the modified quasichemical pair model. The compact equal-coordination restriction and transfer of RK inputs are specified in the derivation.
- [Dixon et al.](https://doi.org/10.1016/j.molliq.2024.125056), [DOE manuscript](https://www.osti.gov/servlets/purl/3028744) and [supplement](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx). Tables 6–8 give seven comparisons including three estimates of the same invariant. The one_NKC sensitivity keeps the first of these three. Table 9, Sec. 4.5 and the S6 5 mol% heating value provide the quaternary comparison. The experimental S6 mean 661.55 K and the descriptive 2.4 K are distinct from one heating value. Composition multiplied by 100 gives mol%. [Tolman et al.](https://inldigitallibrary.inl.gov/content/uploads/50/2026/04/Sort_111146.pdf#page=12) give 10 wt% onset and endset intercepts and separate FactSage calculations for the nominal recipe. [Sekiguchi thesis](https://repository.dl.itc.u-tokyo.ac.jp/record/2004895/files/A37006.pdf#page=31) documents the pressure point.
- For an independent plot audit use **pdfimages -j** on the DOE manuscript matching the [parent SHA256](../entropy_transfer/sources.md). Use images 007, 010, 013 in native pixels for Figures 6, 8, 10. At the [upper symbol columns](../entropy_transfer/inputs/iso_pixels.csv), read the center of the highest boundary of the white phase fields against the blue liquid region. Ignore labels and marker disks. At obscured points interpolate from nearby columns about six pixels to either side, respecting changes of branch. The manual readings are [stored explicitly](published.py) in source order, with the same [axis calibration](../entropy_transfer/inputs/iso_axes.csv) as the markers. The residual is the marker row minus the boundary row times kelvin per pixel. A combined four-pixel vertical displacement costs about 2–7.4 K depending on panel. This sensitivity does not cover slope times horizontal placement error. These are approximate readings and cannot rank near ties. For new surfaces panels.csv includes corner shifts from the earlier convention. Do not pool fixed-composition markers with invariant reactions.
- The S5 cut uses the supplemental ratio only for Figure 6. The printed case leaves the conflicting ratio as printed. This matters strongly for the rankings. The four observed DSC low peaks, the 10 wt% regression, XRD phase disappearance and the vapor data come from different experiments. A low peak need not equal the equilibrium first-liquid temperature.
- [Argonne 2020](https://publications.anl.gov/anlpubs/2020/12/164486.pdf#page=20), [Argonne 2021](https://publications.anl.gov/anlpubs/2021/10/170664.pdf) and [Rudenko et al.](https://www.mdpi.com/1996-1944/15/16/5603) provide separate total-heat comparisons. The Calvet series in external.csv is illustrative unpublished material. The host assay is tentative. A pass of the six-group screen does not imply agreement with independent series.

The main tables are generated by benchmark.py, published.py, paths29.py, separation.py, joined.py, insertion.py and cycle29.py. The last four contain mathematical diagnostics only. No weights or penalties selected for exclusion enter the physical model. The results describe a research study of homogeneous liquids and specified solid competitors. They are unsuitable as validated engineering property data.
