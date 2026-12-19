# Cycle 1 review and cycle 2 decision

Opened 01:19 UTC on 18 December 2026. Review for the 03:19 UTC checkpoint. This stage changes the scientific diagnosis and preserves the 391 original rows.

## What survived and what failed

1. **Liquid stability.** Both archived Study 38 and its full ion-rule extension have a continuous interval lower bound of 0.20 times ideal curvature on both separate halides across the five-cation simplex from 450 to 1500 K. A 0.25 bound fails in some very dilute chloride corners. This certifies a property of a nominal equation. Temperature errors remain.
2. **First melting.** Under the adopted LiF–NaF–RbF solid phases, two reports force a minimum worst error of 10.5 K if both describe first melting at their nominal compositions. Changing only the liquid cannot help. See [the shared-facet derivation](FACET.md).
3. **Last melting.** [The new conditional ordering result](FINDINGS.md) uses four plot symbols with no tabulated eutectic. Both baseline liquids have too little variation in curvature by direction to explain the NaF–KF–CsF ordering for any energies on the tested solid composition set. Even a four-pixel reading scenario leaves at least 12.95 K peak error. A second set of compact polynomial exclusions requires the reported eutectic. It weakens if deep metastable convexity or thermal constraints are removed. None of this proves a source error.
4. **Worst-case surprise.** A seemingly encouraging 24-row numerical subset misses a second LiF–NaF–CsF composition from the same supplement. Adding all five remaining tabulated liquidus readings raises the Study 38 peak from 24.82 to 53.37 K. Retain both scopes and the full ledger. Do not assume the phase temperatures can be equated with the plotted upper symbols at nearly the same composition.

| Panel | Study 38 RMS / equal-system RMS / max, K | SP RMS / equal-system RMS / max, K | Strict passes 38 / SP | Width coverage 38 / SP |
|---|---|---|---|---|
| Original 391 | 15.16 / 17.97 / 60.31 | 18.26 / 29.22 / 97.94 | 245 / 256 | 1/15 / 1/15 |
| 24 unstarred numerical liquidus entries inside the ledger | 15.02 / 15.84 / 24.82 | 23.19 / 31.48 / 63.89 | 13 / 15 | 1/8 / 1/8 |
| 29 unstarred numerical entries across three tabulations | 19.37 / 22.96 / 53.37 | 22.62 / 27.15 / 63.89 | 16 / 16 | 2/11 / 2/11 |

In the last panel Study 38 has two errors over 40 K and two fully passing systems of five. SP has three and zero. The five additions are S4 cooling twice, S5 heating and cooling at Li/Na/Cs 0.21/0.40/0.39, and S6 cooling. These records were available to earlier studies. They are retrospective stress tests with correlated measurements. The 29-row panel gives 15 votes to one chloride. The two starred LiF–CsF thesis entries and zero-rate endset remain in a separate sensitivity panel. The nominal 31.1 K conflict at x(CsF)=0.75 persists. One cannot meet the full historical target with a single-valued curve at the nominal feeds.

## Provenance and reproduction

Run provenance.py and numerical_panel.py. [Every ID](results/event_map.csv) receives an event class before any error is read for scoring. Family labels are hints and can be incomplete. The map distinguishes 25 compiled entries, six reported or provisional invariants, three review contacts, 330 diagram symbols, 24 unstarred numerical liquidus readings, two starred readings and one intercept. See [panel scores](results/panel_scores.csv), [all numerical observations](results/numerical.csv) and [their scores](results/numerical_scores.csv).

- [Janz et al., Table I](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds61p1.pdf#page=53) was checked against the archived phase lists, including 25 ledger entries. Entries 2434, 2463 and 2498 all cite 2917, Chernov, Bugaenko and Antishko, 1976, pp. 214–218 (PDF p. 241). Thus ID 517 is a compiled eutectic sharing source lineage with 516 and 518. The laboratory protocol and original traces remain unverified. Entry 2349 cites compilation 512. [ORNL-2548, pp. 22–24](https://moltensalt.org/references/static/downloads/pdf/ORNL-2548.pdf#page=28) repeats the earlier 426 °C report and labels the Barton results preliminary. The file digest of the Janz PDF is 3afd5b2a0a79c86348518e401057da8d6c4ac20e0820a1f8d6da9fef326fe003.
- [Sangster and Pelton pp. 515–516](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=8) describe the diagram behind LiF–RbF points 432–440. Ref. 39 underlies the assessment. Its assessed inaccuracy estimates are not measurement widths. Janz 2665 prints 56 in LiF-first order. The review and [ORNL p. 16](https://moltensalt.org/references/static/downloads/pdf/ORNL-2548.pdf#page=22) support 44% LiF for the 470 °C contact. For LiCl–CsCl, Janz 1564 points to ref. 1223. Compare [SP Tables 3–4](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=14) for the 306 and 332 °C alternatives and proposed compounds. A reference number denotes lineage, never independent validation.
- [Dixon supplementary tables S3–S6](https://ars.els-cdn.com/content/image/1-s2.0-S0167732224011127-mmc1.docx) give 11 explicit liquidus readings. S5 verified against the Word table, SHA256 65e25ce319f70f8d3acac0e8860d231095751903e800d96bfead11dc262cafef. The [Fig. 6 caption](https://www.osti.gov/servlets/purl/3028744#page=15) says LiF/CsF 1.85. S5 implies 0.53846. Preserve both readings without swapping the table. [Kang Table 1](https://doi.org/10.3390/ma15186411) supplies 15 unstarred interior liquidus readings. [Lipkina thesis Table 5.2](https://ontariotechu.scholaris.ca/server/api/core/bitstreams/ca9c16fe-619f-44bc-85bc-75ec815e3e51/content#page=112) supplies three unstarred and two flagged values. [Tolman Table 1](https://inldigitallibrary.inl.gov/content/uploads/50/2026/04/Sort_111146.pdf#page=12) supplies the extrapolated endset. See the [earlier evidence ledger](../../mathematical-thermodynamics/overlap36/sources.md) for extraction details.

## Locked next tests

Keep Study 38 as the reference. First compare exact replacement of each binary parent contribution using archived SP terms, including their effect on the entire mixture and both numerical S5 compositions. Include sham reconstruction, both halides, and a global comparator. These assess leverage only. Existing empirical SP parameters do not count as a new compact molecular model. Next test whether any mechanism based on the local ionic environment can reproduce the required curvature rotation while respecting binary limits, caloric data and the ten-entry budget. Diagnose NaCl–RbCl and LiCl–CsCl separately. Keep the same criteria for RMS, peak, coverage, physical derivatives and transfer in [the protocol](../PROTOCOL.md). Prioritize learning which terms cause each error over increasing the number of functions.

## First decision table for the two LiF–KF–RbF feeds

| ID | Source and assignment | Study 38 first / last error, K | Two-contact solid first / last, K | Decision |
|---|---|---:|---:|---|
| 517 | Janz 2463, 50/24/26, 441 °C, no width found | −38.30 / +7.13 | −7.54 / +7.13 | The upper temperature alone passes. Even the challenger has a 14.67 K span. |
| 523 | ORNL §3.10, 40/32.5/27.5, preliminary 440 ± 10 °C | −37.68 / +40.95 | −7.77 / +82.38 | The two-contact phase helps the onset and worsens the endset. |
| 524 control | ORNL §3.11, Na/K/Rb 21/5/74, 621 ± 10 °C | +5.83 / +60.12 | +8.03 / +60.26 | Onset success leaves the upper failure intact. |

For 517 and 523, suppose the liquid is the actual eutectic composition yielding LiF, LiRbF₂ and a regular (K,Rb)F solid with 2500 J/mol interaction. All K must enter the latter. Its Rb fraction u is bounded above by x_Rb/(x_K+x_Rb). At coexistence the Rb potential relative to crystalline RbF must be both RT ln u + 2500(1−u)² and D(T) of [the facet analysis](FACET.md). D decreases over these intervals and the first expression increases in u and decreases in T. Taking the most favorable endpoints independently gives a conservative exclusion.

| ID | Maximum u by mass balance | Minimum u needed in ±10 K | Minimum lowering of LiRbF₂ per mole of salt | Lowering still necessary after allowing 2 mole percentage points of redistribution |
|---|---:|---:|---:|---:|
| 517 | 0.520 | 0.8697 | 1.238 kJ/mol | 1.067 kJ/mol |
| 523 | 0.4584 | 0.8716 | 1.532 kJ/mol | 1.371 kJ/mol |

Thus even the more favorable feed 517 cannot be that three-solid eutectic in this model. The inequality permits a two-solid trough or a different topology. A negative change of the indicated scale is only necessary if the compound alone changes. Stabilizing it further also preserves the LiF–NaF–RbF common-facet obstruction at 709.65 K for the nominal feeds on the Rb-rich side. The independent source need is the actual coexisting phase set, solid compositions, composition assay and both endpoints. Run reaction40.py for [bounds](results/reaction40.csv) and [endpoint errors](results/endpoint40.csv).

For the NaF–KF–CsF discrepancy, see the [precipitate composition diagram](results/composition.pdf). A correction to binary solid energies alone is insufficient under the stated assumptions. A missing solid would need significant Na and Cs together. A true ternary phase remains possible. This is a discriminator for future diffraction evidence.
