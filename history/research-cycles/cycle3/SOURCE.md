# What is actually measured on the two LiF–NaF–CsF cuts?

Read [Dixon et al., manuscript pp. 2–3, 7–8, 11–12](https://www.osti.gov/servlets/purl/3028744#page=15) alongside [the Word supplement, especially S3 and S5](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx) and [the original publication](https://doi.org/10.1016/j.molliq.2024.125056). Checksums of both local documents match the [earlier ledger](../../mathematical-thermodynamics/overlap36/sources.md). This is a second reading of the same source. [Source calculation](source42.py) · [plot coordinates](results/figure6.csv) · [mass balance](results/isopleth.csv) · [contours](results/projection.csv).

## A ratio can be checked independently of temperature error

Figure 6b's printed LiF/CsF ratio of 1.85 would require 64.91 mol% LiF on the NaF-free edge. In the low-temperature field the phases shown are CsF, LiCsF₂ and a sodium-rich (Na,Li)F solution. At zero Na the last phase has zero amount. CsF and the equimolar compound can carry at most 50% LiF under the archived solid assumptions. The alleged cut starts outside that field. Reversing the caption gives 35.09%, consistent with S5 at 35.00%. In the paper's Table 2 the Cs-rich eutectic lies at 62% CsF at 749.1 K. The section in Figure 6b starts on the CsF side, also consistent with this interpretation.

For bulk L,N,C fractions and Li mole fraction u in the Na-rich solid, the assemblage requires

    L − C ≤ N u / (1−u).

At N = 0.40 the printed cut would need u ≥ 0.3091 or an additional Li-rich phase. Swapping the S5 Li and Cs columns requires u ≥ 0.3103. Neither fits the 0.085 cap used in this project. [Sangster and Pelton, printed p. 514](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=7) discuss the 8.5 mol% binary solubility near the eutectic. The extension to other temperatures and ternaries is an assumption. Figure 6a has a different field. The CsF plus LiCsF₂ plus sodium-rich mixture would need u ≥ 0.2708 at 0.456/0.140/0.404, which is why the Li-rich side must be checked separately. This does not change any table fractions.

## What the two diagrams show

| S5 feed in Li,Na,Cs order | S5 events K | Re-read DSC marks K | Nearest historical mark at plotted Na | Calculated projection near feed |
|---|---|---|---|---|
| .456, .14, .404 | Heating liquidus 740.4 and eutectic 730.2 | ≈796.3 and 740.4 | 747.3 at .14048 | ≈794 K |
| .21, .40, .39 | 1037.3 heating and 1040.6 cooling, both liquidus | ≈1035.4, marks overlap | 985.1 at .40519 | ≈1025 K |

The first upper triangle cannot be reconciled with the liquidus label in S5 by a few pixels. The lower triangle lands at the tabulated liquidus. A 730.2 K symbol is not discernible there. The second diagram's high DSC mark lies above the historical source. The older points are redrawn visual-polythermal measurements attributed to Bukhalova and Sementsova (1965). The original 1965 scan was not available for this analysis. In particular, an exact decimal grid and the original errors of that work are unknown. The plotted x of the new S5b mark is .4041, also shifted from .4000. Screen these coordinates against digitization and shared axis shifts. Do not assign them independent assay precision.

For reproduction use Poppler to extract page 15 with `pdfimages -f 15 -l 15 -j manuscript.pdf fig`. Stack 000 and 001 vertically for the computed ternary projection and read 002 for the two cuts. JPEG hashes in order are 9066ef628dce4cae01fa82ea6dded8358e1ad8cfdada80d2ef59e479fa9b305b, a269e90d6af5ff822fc6754b3d3b09bb555115034196836139d58913c5eb6179 and 8b3354c6758c05b255b6f4c03734fe17dd32880c10b2bf9cd4afaa0ef3f0cf37. Triangle corners (Cs,Li,Na) are (138,1011), (1214,1011), (676,85). Use local linear contour spacing in the file's vertical direction at each feed. The first estimate extends about four pixels beyond the 800 K contour, so it is especially approximate. Swapping Li and Cs at the second feed gives about 1000 K. None of these computed contours is an additional measurement.

## Limits of the available uncertainties

The manuscript specifies a ±0.1 mg balance, 100–150 mg powder preparation and 30–50 mg portions. Non-quenched specimens used calibrated heating and cooling at 2, 5, 10 and 20 K/min. The ±3 K instrument scale is used only as a separate sensitivity for S5. The S5 column has no numerical per-event width. Supplement section S3 describes selected scans in two other systems. S5 peak traces, individual rates and assayed post-run composition are unavailable here. The [2025 dissertation record](https://scholarcommons.sc.edu/etd/8257/) gives a May 2027 download date. It was not used as evidence. The 3.3 K difference between readings cannot exclude a common composition or endpoint bias.

[The composition and enthalpy test](ORDER.md) uses the table as printed, treats the reversed figure ratio as a scenario, and retains both events. It makes no finding of transcription error. The most useful additional evidence would be the two original S5 traces with sample IDs, masses, composition assays, calibration and agreement on the specific peak corresponding to complete melting. A second need is the original x-grid for the 1965 cut near 40 mol% NaF.
