# Literature and extraction record

21 December 2026. We searched for calculated liquidus curves of the five named binaries in the public FactSage collection, the ORNL database inventory, published assessments, DOE manuscripts and dissertations. A usable figure had to show the upper boundary with legible units, composition convention and coverage of every primary interior composition for the system. The study is a targeted comparison. It cannot establish an exhaustive literature ranking.

## FactSage diagrams

Bale and Bélisle, FACT-Web, [stored phase diagram index](https://www.crct.polymtl.ca/fact/documentation/FS_All_PDs.htm), FTsalt, 1 atm. The index names FactSage 8.4. The calculation vintage of the individual stored images is unspecified. The public JPEGs were retrieved from CRCT. Certificate validation failed for that host in the research environment and the static diagrams were retrieved without TLS certificate verification. The recorded hashes identify the bytes used. The catalogue, axis labels and composition endpoints were checked. No binaries were executed from the site. The study did not access any commercial database files.

| System | Direct image | x is the mole fraction of | Top of vertical axis in °C |
|---|---|---|---:|
| LK-Cl | [KCl-LiCl.jpg](https://www.crct.polymtl.ca/fact/documentation/FTsalt/KCl-LiCl.jpg) | LiCl | 900 |
| LK-F | [KF-LiF.jpg](https://www.crct.polymtl.ca/fact/documentation/FTsalt/KF-LiF.jpg) | LiF | 1000 |
| NC-Cl | [CsCl-NaCl.jpg](https://www.crct.polymtl.ca/fact/documentation/FTsalt/CsCl-NaCl.jpg) | NaCl | 900 |
| NC-F | [CsF-NaF.jpg](https://www.crct.polymtl.ca/fact/documentation/FTsalt/CsF-NaF.jpg) | NaF | 1050 |
| NR-F | [NaF-RbF.jpg](https://www.crct.polymtl.ca/fact/documentation/FTsalt/NaF-RbF.jpg) | NaF, reverse the RbF axis | 1100 |

Native images are 640 by 504 pixels. Read left and right edges at u=76 and 620. Top and bottom are v=76 and 452. The lower temperature is 0 °C. For NR-F use u=620−544x. Otherwise u=76+544x. The code uses T=273.15+T_top(452−v)/376. The inset names in [extract.py](extract.py) define rough corridors around the upper phase boundaries. Within each corridor the first dark pixel in the column defines the boundary. A local line through up to five columns reduces pixel rounding. The eutectic cusp is retained separately. The traces were visually checked on the native images. Only coordinates of the calculated boundary are retained in [ft.csv](ft.csv).

## Individual studies

Coordinates in [articles.txt](articles.txt) are zero-based column and row in the first image on the specified PDF page. The scale and anchors appear in [compare.py](compare.py). When symbols obscure the liquidus, bracket the gap on the visible curve and interpolate between points on the same arm. Read the liquidus rather than the horizontal eutectic arrest. A knot at the published invariant is inserted where listed. One- and two-pixel displacement tests cannot capture all curve assignment or interpolation errors.

* **Sridar, Hao and Xiong**. [KCl–LiCl, DOE PDF page 10, Fig. 1](https://www.osti.gov/pages/servlets/purl/2259214#page=10). File sr.pdf. Use the left phase diagram with KCl increasing to the right. Table 3 gives x(LiCl)=.591 and 629 K. The figure caption and prose differ on panel lettering. Follow the actual axes. Experimental symbols crowd the minimum. The study includes halite solubility. Replacing its pure-component standards by ours would change its model.
* **Glazoff, Charit and Sabharwall**. [INL/JOU-13-30754, PDF page 9, Fig. 2](https://www.osti.gov/servlets/purl/1177210#page=9). File lf.pdf. Read the cyan Thermo-Calc SALT1 boundary against mole fraction KF. The plot has its minimum near x(LiF)=.50. The prose uses ambiguous mole-percent notation. We use the graph consistently, without shifting the cusp to the prose value.
* **Alders (2026)**. [TU Delft dissertation, Fig. 8.1](https://doi.org/10.4233/uuid:5d423f49-aef1-45a9-96ec-a994fcb8f043), [PDF](https://pure.tudelft.nl/ws/portalfiles/portal/267808068/TUD_Dissertation_FINAL.pdf#page=151). File tud.pdf. Printed page 141, PDF page 151 in the downloaded version. Poppler rebuilt a missing cross-reference entry before extracting the 1003 × 703 image. Use x(NaCl) directly and ignore the horizontal transitions below the liquidus. This figure compares with Murgulescu and Sternberg. Historical data overlap is possible.
* **Dixon et al. (2024)**. [Journal of Molecular Liquids](https://doi.org/10.1016/j.molliq.2024.125056), [PDF page 12, Fig. 3b](https://www.osti.gov/servlets/purl/3028744#page=12). File dixon.pdf. Read the solid black line separating the blue liquid field from the two-phase region. The red, dotted and dashed alternatives are distinct. Table 3 gives x(CsF)=.764, 883.6 K. Reverse the axis. Where the curves nearly coincide, their widths limit separation. The additional 13 observations are from this same figure and are vulnerable to correlated digitization error.
* **Yin et al. (2019)**. [Journal of Fluorine Chemistry](https://doi.org/10.1016/j.jfluchem.2018.09.008), [PDF page 5, Fig. 4](https://www.halide-crylink.com/wp-content/uploads/2020/06/10-Thermodynamic-description-for-the-NaF-KF-RbF-ZnF2-system.pdf#page=5). File rb.pdf. Reverse the mole fraction RbF axis. Insert the calculated invariant at x(RbF)=.673, 941 K. The ordinate is in °C.

## Optional original-image check

Save the five images and five source PDFs, in a separate directory. Use the exact filenames. From the study directory, with D pointing to that directory, run

    pdfimages -f 10 -l 10 -png "$D/sr.pdf" "$D/sr"
    pdfimages -f 9 -l 9 -png "$D/lf.pdf" "$D/lf"
    pdfimages -f 151 -l 151 -png "$D/tud.pdf" "$D/ald"
    pdfimages -f 12 -l 12 -j "$D/dixon.pdf" "$D/dx"
    pdfimages -f 5 -l 5 -png "$D/rb.pdf" "$D/rb"
    (cd "$D" && sha256sum -c -) < sources.sha256
    python extract.py "$D" > "$D/retraced.csv"
    diff -u ft.csv "$D/retraced.csv"
    python overlay.py "$D"

Inspect the resulting overlays in D. Plot axes and annotations are excluded from the interpolation. A later change to any public image requires a fresh audit of its calibration. The source PDFs and original figures are not redistributed.

## Boundaries of the evidence

[ORNL's MSTDB-TC 4.0 inventory](https://msd.ornl.gov/data-tc/) lists KF–LiF, CsF–NaF, CsCl–NaCl and KCl–LiCl. No NaF–RbF entry was found. [Access instructions](https://mstdb.ornl.gov/about/) describe the account and membership requirement. No usable distribution was available in the project. Dixon et al. describe the CsF assessment in the database development program. Their paper cannot substitute for a run of the current database.

The archived predictions use the project's reconstruction of [Sangster and Pelton](https://doi.org/10.1063/1.555803). The assessed reference functions and prior exposure to historical measurements preclude blind validation. The measurements include [Basin et al.](https://doi.org/10.1134/S003602360809026X), [Lipkina et al.](https://doi.org/10.1016/j.jnucmat.2022.153901), [Deadmore and Machin](https://doi.org/10.1021/j100835a502), [preliminary ORNL diagrams](https://digital.library.unt.edu/ark%3A/67531/metadc1016322/m2/1/high_res_d/4234144.pdf#page=32) and historic transcriptions. See molten-activity/sources.md, molten-variational/theory.md and molten-salt-design/history/mathematical-thermodynamics/overlap36/sources.md in the accompanying parent archive for the complete observation provenance and original reuse notice.
