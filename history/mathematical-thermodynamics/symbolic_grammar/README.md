# Study 33 | Four layers for symbolic molten fluoride thermodynamics

Read the [six-page report](report.pdf). **Keep the trace reference.** The framework works as a transparent test of molecular hypotheses. This search found no reliable predictive advantage for growing more branches. Study 33 uses finite symbolic regression over Gibbs functions. No continuous liquid parameters were optimized, no neural network was trained and no molecular simulation was performed.

## Reproduction

Use the workspace or extract [the full archive](../symbolic_grammar_study.zip) with sibling directories intact. From the extracted root verify the manifest before running the build.

~~~bash
sha256sum --check --quiet SHA256SUMS
python -m pip install -r symbolic_grammar/requirements.txt
bash symbolic_grammar/reproduce.sh
~~~

The tested environment has Python 3.13 and pdfLaTeX with Latin Modern and the packages named in [report.tex](report.tex). Use **--numbers** to omit plots and TeX or **--no-tex** for tables and vector figures. Run **python bundle.py** from this study directory in the full workspace to package the results. The build reruns the present search from inherited model and experimental inputs. The code uses assertions, so run without Python optimization flags. Tables contain numeric results at full precision. Report text and interpretations are authored for the supplied inputs.

## What is shared

L, N, K and C mean LiF, NaF, KF and CsF. Use neutral formula-unit mole fractions, K, J/mol, J/mol/K and Pa unless noted. The model is the [frozen trace response](../entropy_transfer/pathscores.py) plus a sum over three unlike triples. See [the background derivation](../statistical_network/theory.md) and [Study 30](../fluoride_competition/README.md). The ten inherited adjustable liquid coefficients comprise three shared ordering, three Li–Cs enthalpy, three weaker interaction and one entropy coefficient. Fixed descriptor tables, experimental standards and the decision among structures carry additional information. A parameter count alone does not capture the risk of overfitting.

### Layer 1 — molecular descriptors

[Descriptors](results/descriptors.csv) use the inherited 1.96, 2.31, 2.69 and 3.04 Å contacts converted to bohr. [Salanne et al., Tables III–IV](https://arxiv.org/pdf/1204.1427) and the [source ledger](../entropy_transfer/sources.md) give repulsion and polarization inputs. The cation and fluoride polarizabilities are response proxies in atomic units. The spring is the second derivative of the repulsion in J/mol/bohr². The odds column records prior coordination proxies for context and does not enter the new gates. Field, displacement and softness represent $D^{-2}$, $\alpha_F D^{-2}$ and $\alpha_i D^{-2}$ in atomic units.

### Layer 2 — six mechanisms

[grammar33.py](grammar33.py) calls [the shell library](../fluoride_competition/shell30.py) with one contact per species and equal fractions. [Node energies](results/leaves.csv) are for the unlike triplet before multiplying by its probability. Each uses the same number of contacts in its pure reference.

* Shared, cloud and wall minimize one harmonic mismatch as given on page 2.
* Charge uses $s_i=\alpha_i/D_i^2$, $s_F=1/\langle D_i^2/\alpha_{F,i}\rangle$ and $v_i=1/D_i$. Minimize $\sum_i [q_i^2/(2s_i)-v_i q_i]+(\sum_i q_i)^2/(2s_F)$. The fluoride balances the total cation shift. Multiply by a molar Hartree and subtract the pure-shell interpolation. These descriptors do not establish actual changes of oxidation state.
* Pair takes $\sum_{i<j}4H^E_{ij}(1/2,900\ {\rm K})/6$ from the response-off model. Keep this control fixed across the 441 background paths. It could duplicate information already captured by binary thermodynamics.
* Vibration uses three isotropic, fixed-cation harmonic modes. Use $3RT\ln[\sinh(u)/u]$ with $u=\hbar\omega/(2k_BT)$ and $\omega^2=\sum_i k_i/(3m_F)$ in consistent units. Subtract the three pure-shell values averaged at the same temperature. This is a quantum correction to a classical oscillator reference.

### Layer 3 — which expressions are legal

The [catalog](results/grammar.csv) has one zero and seven gates times 41 alternatives. There are six single leaves, fourteen unordered sums, fifteen two-leaf partitions and six partitions against zero. Shared and cloud cannot be added since they model related deformations. The remaining sums still assume separable contributions. The normalized partition uses equal priors. Its heat capacity includes the positive enthalpy variance divided by $RT^2$. These are model assumptions. No evidence here identifies unique microscopic populations.

The unlike-triplet probability $6x_ix_jx_C$ multiplies a second draw of three independent contacts from the entire composition. **All** has weight one. **Rich**, **isolated** and **crowded** count at least one, zero or at least two Cs contacts. **Small** and **middle** require at least one contact of the corresponding distance rank within the triple. **Mixed** requires both smaller species. The random draw reproduces mean species counts. It does not enforce inter-shell connectivity. The product vanishes on every binary edge and on Cs-free FLiNaK. The active partial molar corrections also vanish there. A derivative for an absent component at infinite dilution can remain finite.

### Layer 4 — tests and selection

* [screen33.py](screen33.py) computes [phase predictions](results/predictions.csv) and [ternary stability](results/physics.csv). The ideal-mixing Hessian defines the metric for curvature. [select33.py](select33.py) checks [quaternary conditions](results/preflight.csv) on individual replacements, common formulas and the assembled choices. If an assembly fails, test subsets with one or more terms set to zero. Local selection is a staged search. Only the later necessary-condition test covers the full Cartesian product.
* [Scores](results/scores.csv), [system breakdown](results/by_system.csv), [fold choices](results/folds.csv) and [point predictions](results/held.csv) separate leaf, tree and simplicity-sensitive selection. Suffixes **shared** and **local** hold out a panel, **system** holds out all markers for one ternary with one common expression selected on the others, and **full** reuses all markers for scoring. In a local fold only the withheld system's selected expression contributes to that test curve. System tests still use fixed molecular descriptors, background chemistry and non-marker screens. These are conditional transfer tests within one compilation.
* The training loss is the larger of RMS/reference RMS and peak/reference peak. Within tolerance of its minimum, choose the simplest, then lower loss, lower mean ratio and catalog order. Complexity assigns one to a single leaf, three to a combination and one extra for a gate. The simplicity sensitivity allows 1 K after multiplying the loss difference by the training reference RMS. This is an illustrative policy. It has no uncertainty interpretation.
* [Dixon et al.](https://doi.org/10.1016/j.molliq.2024.125056) supply the panels. The [archived extraction](../entropy_transfer/sources.md) varies center and axis positions by two pixels. The outside error is the gap between the vertical plotting interval and the range of three calculated temperatures using the center and two horizontal extremes. This is a graphical sensitivity measure. Experimental uncertainties, event identification and composition errors remain separate. S5 and printed substitute alternative ratios on the same observations. Never pool their counts.
* [validate33.py](validate33.py) checks [reaction comparisons](results/validation.csv), [ties](results/ties.csv), [external heat capacity](results/thermal.csv) in J/g/K, [melting paths](results/paths.csv), [assembled properties](results/network.csv), [local curvature](results/curves.csv), [crossings](results/scan.csv) and [curve shapes](results/sections.csv). The selected rules were rescanned at 77 temperatures over 550–1360 K, including plotting extremes. The maximum discrepancy from bisection was under 0.000001 K. A finite scan can miss a narrow reentrant branch. The scalar phase solver uses the same Gibbs correction as the search. A temporary callback directs the earlier curvature routine to the new expressions. Vector interpolation is used only for locating phase crossings. See [Study 31](../melting_events/README.md) for calorimetry, sampling and measurement provenance and [Study 32](../symbolic_faces/README.md) for the earlier comparison.
* [test33.py](test33.py) checks derivatives, Euler and Gibbs–Duhem identities, edge limits, marker matching, exclusion of held-out labels, small exhaustive searches, the stored certificates and the closest combination.

## Reading the exclusion result

[The discrete calculation](bounds33.py) uses the trial vector and solid supports from [the earlier audit](../fluoride_competition/audit30.py). The [discrete table](results/discrete.csv) gives the maximum over assemblies, crystal cases and background paths of the smallest margin. Columns LNC, LKC, NKC, solid and path are zero-based indices. Evaluated counts final blocks of 441 paths reached after safe pruning. Each block represents one liquid assembly and one solid case. The last columns give the actual margins of a maximizing case. All values are on a molar energy basis. The default vapor conversion counts one Cs for a monomer and two for a dimer. Alternative rows remove the dimer, replace the monomer reference or omit pressure. Numerical checks use double precision.

In each branch the minimum of componentwise optimistic upper bounds and any nonnegative normalized weighted sum of margins both bound the achievable minimum from above. The smaller bound can be used for pruning. The solver only searches inequality weights. This never changes a thermodynamic coefficient. [Global weights](results/bounds.csv) can give an inconclusive positive bound even if every discrete assembly fails. The [extended audit](results/extended.csv) and [its weights](results/witness.csv) add a grid of 36 trial compositions including the original trial. [Separate certificates](results/certificates.csv) fix each ternary-stable LKC choice in turn at 651.75 / 671.2 K and bound the other two stable triples independently. The largest is −8.51 J/mol. The direct discrete maximum for the larger unrestricted set is −4.74 J/mol. The closest LNC expression, 167, has negative local curvature.

An excluded interpretation assumes a supported all-solid bath through the lower test temperature, a homogeneous ternary by the upper test temperature, a homogeneous 10 mol% quaternary by 732.5 K, the stated solids and, when included, the pressure conversion and interval. The 651.75 K intercept has no separate measured uncertainty. A negative result this small does not establish an experimental contradiction. A positive result does not establish sufficiency. These calculations cannot qualify a salt mixture for engineering use.
