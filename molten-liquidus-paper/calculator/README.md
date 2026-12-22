# Binary molten-salt liquidus calculator

The calculator implements SEAM (pronounced “seem”), Strain and Entropy in Alkali Halide Melts, as defined by Eq. 9a in the manuscript. This folder stands alone. Run from this directory with Python 3.10 or newer. No dependencies beyond the standard library are needed. The calculation was tested with Python 3.13.

    python liquid.py
    python liquid.py NC-F 0.4
    python liquid.py NR-F 0.45 --temperature 1100

Add `--modes 2` to any of these commands to use the two-direction NaF–CsF alternative. All other mixtures retain their original equations. The default is three directions. Two directions improve stability under the tested variations of distance, region size and thermal allocation. Its 91-point RMS is 9.26 K and its maximum absolute error is 23.62 K.

The first command recomputes the retrospective comparison for the 91 primary readings. Use --panel alternative to exchange historical transcriptions or --panel archive for the original 101 entries. The low-level reproduce() function returns all archived observations. The second finds the last-solid temperature at a specified feed and returns properties there. The third returns properties of the homogeneous liquid at a separate temperature along with the feed liquidus. Below the liquidus these are properties of the continued liquid. Pure endpoints are supported for the melting temperature. Use interior mole fractions for chemical potentials.

| Code | First salt | Second salt | Audited range |
|---|---|---|---|
| LK-Cl | LiCl | KCl | 600–1300 K |
| LK-F | LiF | KF | 600–1300 K |
| NC-Cl | NaCl | CsCl | 744–1300 K |
| NC-F | NaF | CsF | 600–1300 K |
| NR-F | NaF | RbF | 600–1300 K |

The fraction x is for the first neutral salt. The liquid activity standard is its pure liquid. Each component crystallizes as the pure solid. A positive liquid minus solid potential means a solid lowers the Gibbs energy. A liquidus root requires one zero and a nonpositive second potential. Both vanish at the eutectic. Activities, entropy, heat and the thermodynamic factor come from one molar Gibbs energy. Jet carries a value and two derivatives at the given x. The scalar evaluator loads only constants.json for predictions. The observations file is read only for the comparison command.

The model is exploratory. The absolute maximum error is 23.48 K and 15 of 91 readings miss a 10 K criterion. Basin et al. report a common measurement error of ±2 K for 14 tabulated temperatures. Comparable estimates are unavailable for the remaining readings. The LiCl–KCl mixing heat disagrees with all three reported calorimetric intervals near 1070 K. The unusual variations in response in NaF–CsF and NaF–RbF are uncertain. The model has no independent prospective validation and should not determine operating or safety limits.

## Inputs and origin

- The fusion coefficients give ΔG in J/mol as a+bT+cT²+eT ln(T)+f/T. T is in K. H and S arrays are the expanded polynomials from the [Sangster–Pelton assessment](https://doi.org/10.1063/1.555803) used by the project. The array index is the power of x. Several assessed liquid coefficients were originally estimated from phase diagrams.
- The energy coefficient called strain, the LiCl–KCl exchange term, and the invariant coordinates come from the archived strain and exchange calculations. The prescribed LiCl–KCl composition is 0.58. Distances are in Å. Pure coordination and anion stiffness proxies set the other scales. The NaF–RbF factor ceiling is calculated in a reversible six-unit model under an assumed entropy budget. All these values are fixed. They are not independent measurements of cluster geometry in a mixture.
- The accompanying provenance/molten-activity.zip includes the original research note, input exporter, derivations and cross-checks in molten-variational/. Historical data are tabulated or digitized. Main sources are [Basin et al.](https://doi.org/10.1134/S003602360809026X), [Sangster and Pelton](https://doi.org/10.1063/1.555803), [Lipkina et al.](https://doi.org/10.1016/j.jnucmat.2022.153901) and [ORNL-2548](https://doi.org/10.2172/4234144). The two historical NaF–CsF transcriptions represent the same study. The primary comparison excludes SP_ref49. Retain this provenance with any copies. No additional license or rights to third-party content are implied.
