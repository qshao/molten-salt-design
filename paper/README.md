# Excess Entropy and Calorimetric Constraints on Crystallization in Molten Alkali Halide Mixtures

**Qing Shao** · Department of Chemical and Materials Engineering, University of Kentucky

Research manuscript prepared in AIChE Journal style. The [author checklist](CHECKLIST.md) records outstanding submission details.

[Read the manuscript](manuscript.pdf) · [Supporting Information](supporting.pdf) · [Graphical abstract](graphical.pdf) · [Plain-language summary](plain-language.txt)

See [Notation](manuscript.pdf#page=40) for the article symbols and units. [Appendix A](supporting.pdf#page=57) also defines the local notation in the derivations and tables. Edit [notation.inc](notation.inc) for the shared definitions and [derivations.inc](derivations.inc) for the supplementary ones.

## Why the eutectic and the liquidus respond differently

[Pages 34–35](manuscript.pdf#page=34) explain why the entropy change associated with transferring a salt to its crystal affects the liquidus differently from the eutectic temperature. [Section S10](supporting.pdf#page=51) gives the liquid functions for the five systems. [Table S23](supporting.pdf#page=55) compares the initial derivative and the finite change obtained by solving simultaneous saturation.

## Why two descriptions of the same melt predict different phases

[![Two equal-enthalpy liquids have different entropy slopes and KCl saturation temperatures.](figure2.png)](figure2.pdf)

Figure 2 compares two descriptions of molten LiCl–KCl. Both use the same mixing enthalpy at every composition. At 40 mol% LiCl their excess entropies and thermodynamic factors also agree. Their entropy slopes differ, so adding KCl changes the Gibbs energy by a different amount. At 830 K the first calculation gives a liquid and the second gives 0.67 mol% crystalline KCl. The omitted liquidus measurement favors the first result.

The [molecular thermodynamics discussion](manuscript.pdf#page=26) separates the enthalpy and entropy contributions to composition fluctuations and derives the partial molar excess entropy required for KCl saturation. The [independent checks](../tools/check_article.py) use the stored liquid functions and the pure KCl fusion Gibbs energy.

## Follow a calculation

| Question | Paper | Data and calculation |
|---|---|---|
| How do the five melts compare? | [Figure 6](figure6.pdf), Tables 4–5 and S20–S23 | [Calculation](../tools/binaries.py), [liquidus](../results/binary_comparison.csv), [eutectics](../results/binary_eutectics.csv), [heat](../results/fluoride_heat.csv) |
| Which temperatures and crystals were measured? | Figure 1 and Tables S2–S3 | [Original units and labels](../src/saltbounds/basin.csv) and [conversion](../src/saltbounds/data.py) |
| How much does calorimetry narrow the range? | Table 1 | [Bounds](../results/transfer_bounds.csv), [fixed enthalpy](../results/fixed_profile.csv), [method](../src/saltbounds/matched.py) |
| How do A and B differ at 830 K? | Figures 2 and 5 | [Original low and high rows](../results/saturation.csv), [curvatures](../results/saturation_curves.json), [independent equilibrium check](../tools/audit_thermo.py) |
| Do the seven midpoint estimates agree with one liquid? | Tables S3 and S13, Section S8 | [Single-liquid calculations](../results/midpoint_liquids.csv) and [construction](../tools/midpoint_liquids.py) |
| Which baseline is used for heat absorbed on melting? | Table S19 | [Heating paths](../results/heat_comparison.csv) and [enthalpy checks](../docs/THERMODYNAMICS.md) |

## Rebuild or edit

Start in the [repository root](../README.md) and install the locked environment. Use `make reproduce` for a clean calculation without changing the supplied files. To revise the paper in place, run `make paper` followed by `python tools/check_article.py`. The two editable documents are [manuscript.tex](manuscript.tex) and [supporting.tex](supporting.tex). Edit the [generator](figures.py) or its inputs for figures and table rows. The other TeX files are generated. The PNG preview for this page is rendered from figure2.pdf.

For the journal package, run `python tools/pack_paper.py ../article-sources.zip` with an unused destination. It embeds the table rows in the two TeX sources and copies the figure files, compiled PDFs and plain-language summary. The full repository is required to repeat the scientific calculations.

Cite this work using [CITATION.cff](../CITATION.cff) and record the Git commit. The [reproduction guide](../docs/RELEASE.md) lists the files behind the other results.
