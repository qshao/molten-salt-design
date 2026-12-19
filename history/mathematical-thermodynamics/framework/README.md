# A common Gibbs-energy framework for molten alkali fluorides

[Read the seven-page microscopic derivation and tests](reduction.pdf) · [Reproduce the analysis](#microscopic-reduction-and-tests)

**Decision.** Share the equations across systems. Keep the active parameters specific to each salt pair or mixture. Defer optimization until new measurements constrain the mechanisms. The existing FLiNaK coefficients serve as a reproducible reference. No new coefficients were fitted.

**Scope.** Homogeneous, common-anion, monovalent binary and ternary liquids at a fixed pressure. Mole fractions count neutral salt formula units. Under the common fluoride constraint these equal the cation fractions. The first test case is LiF–NaF–KF. The current implementation reports excess properties. Pure liquid functions and independent solid reference functions are required for total properties and phase equilibria. Below the liquidus it describes the continued liquid branch only.

## 1. A single thermodynamic potential

Let $D=\sum_i x_i w_i$ with constant $w_i>0$. At fixed pressure set

$$
g=\sum_i x_i g_i^{\rm liq}+RT\sum_i x_i\ln x_i+g^E,
\qquad
g^E=\sum_{i<j}\frac{2(w_i+w_j)x_i x_j}{D}F_{ij}(T)+RT\lambda P_n(x).
$$

Every pair has the **same** thermal function. With $T_0=1000$ K and pair indices suppressed, use

$$
\begin{aligned}
F(T)={}&U-TS_0+C[(T-T_0)-T\ln(T/T_0)]\\
&+R\min_{-1\le m\le 1}\left\{\tfrac12 Jm^2-T\ln\cosh[(h+Jm)/T]\right\}
+F_{\rm vib}(T).
\end{aligned}
$$

The formula permits nested limits. Inactive terms contribute zero. For $J=0$ take the independent-state limit directly. The positive-field branch uses $h>0,J\ge0$. If ordering is absent set both to zero. No temperature polynomials or composition switches are needed. $U$ and $S_0$ describe only the background at $T_0$. Their sum with the other contributions determines the measurable properties.

- **Background.** Different effective counts of accessible configurations relative to the pure references give $S_0=R\ln\Omega_{\rm rel}$. A temperature-independent multiplicity can change free energy without changing enthalpy. Integrating an approximately constant excess heat capacity $C$ gives the bracketed expression. It is a finite-interval approximation for unresolved modes. A constant $C$ extrapolated to zero temperature would give divergent entropy.
- **Ordering.** For local variables $s_a=\pm1$ with equal normalized reference weights, take an energy in units of $k_B$ equal to $-h\sum_a s_a-J(\sum_a s_a)^2/(2N)$. Its thermodynamic limit gives the minimum above. Eliminating a stable shared displacement of stiffness $\kappa$ coupled linearly with strength $b$ gives $J=b^2/\kappa$ in consistent units. This is a mean-field hypothesis. A local projection can order without a macroscopic dipole. The continuous orientation alternative from the [earlier study](../microscopic/report.pdf) remains a competing hypothesis.
- **Vibrations.** With equal mode counts and externally specified characteristic temperatures $\theta=h_{\rm P}\nu/k_B$, use
  $F_{\rm vib}=RT\sum_r\ln[(1-e^{-\theta_{r,m}/T})/(1-e^{-\theta_{r,0}/T})]$.
  Here $m$ on a frequency labels the mixture and $0$ the chosen reference. Include any constant zero-point shift in $U$ only once. Band assignments and multiplicities require independent evidence.
- **Ternary entropy.** For a fixed population sampled with independent cation labels, $P_n=d!\prod_i x_i^{n_i}/n_i!$ with $d=\sum_i n_i$ and all $n_i>0$. A multiplicity factor $\exp(-\lambda)$ for that count produces the last term. It leaves each binary edge and fixed-composition liquid enthalpy and heat capacity unchanged. The earlier $(1,1,3)$ in Li, Na, K order was selected retrospectively. It is neither a universal motif nor evidence for an isolated chemical species. Omit the term by default for a new system.

All outputs follow from the same potential. In the code $H^E=g^E-Tg_T^E$, $C_p^E=-Tg_{TT}^E$, $S^E=(H^E-g^E)/T$ and $\mu_i^E=\partial(ng^E)/\partial n_i$ at fixed other amounts. For $x_i>0$, $\ln a_i=\ln x_i+\mu_i^E/(RT)$. The homogeneous derivative of the motif includes the factor $1-d$. The implementation evaluates it as a polynomial even at a missing component. Its infinite-dilution partial need not vanish.

## 2. Two predictions that can fail before any fit

### Composition consistency

Eliminating a shared coordinate $u$ from $\sum_i x_i w_i|u-u_i|^2$ gives $\sum_{i<j}x_ix_j w_iw_j |u_i-u_j|^2/D$. Normalizing each binary at equal fractions motivates the common denominator. Pair amplitudes are independent phenomenological free energies. A single positive elastic energy cannot explain arbitrary signs or arbitrary sets of amplitudes.

For $x=x_i$, a binary has $g^E=4x(1-x)F_{ij}/[1-a_{ij}(2x-1)]$ where $a_{ij}=(w_j-w_i)/(w_j+w_i)$. Two consequences follow.

1. At fixed composition the **same shape factor** multiplies $G^E,H^E,C_p^E$. A change in normalized shape with temperature beyond uncertainty would falsify this separation, wherever the equimolar denominator is distinguishable from zero.
2. Since $2\operatorname{atanh}a_{ij}=\ln w_j-\ln w_i$, a ternary with consistent weights requires
   $a_{13}=(a_{12}+a_{23})/(1+a_{12}a_{23})$.
   Determine two asymmetries independently and reserve the third for testing. This is a restriction on the mixing rule even when each pair has different thermal parameters.

The current implementation takes $w_i=z_i^\eta$ for fixed external descriptors $z_i$. Equal weights are the default. The identity is automatic for these weights. Independent observations are required to test it.

### Entropy constrains the thermal response

Consider just the ordering contribution, with $y=(h+Jm)/T$, $m=\tanh y$ and $v=1-m^2$. Differentiating the stationary potential gives

$$
S_{\rm ord}/R=\ln\cosh y-y\tanh y,\qquad
C_{\rm ord}/R=\frac{y^2v}{1-Jv/T}.
$$

The derivative of the first expression with respect to $y$ is $-yv<0$. Any entropy in $(-R\ln2,0)$ fixes a unique positive $y$. Since $h>0$, $0\le J/T<y/m$. Thus

$$
R y^2v\ \le C_{\rm ord}<\frac{R y^2v}{1-yv/m}.
$$

The denominator on the right is positive because $\sinh(2y)>2y$. The upper endpoint is a supremum. This result assumes one normalized two-state variable per equimolar formula unit, constant fields and nonnegative coupling. The bound applies after removing any independently known background or vibrational contributions. It does not constrain the sign of a general excess heat capacity. Passing at one temperature does not guarantee common $h,J$ across temperatures.

**Audit at 1000 K.** Can the previous pair functions be represented by ordering alone after removing the assigned infrared terms? All quantities below are in J/mol/K. The old constant background is deliberately retained in the target of this test.

| Pair | Target entropy | Target heat capacity | Permitted heat capacity | Pointwise result |
|---|---:|---:|---:|---|
| LiF–NaF | −1.363 | 2.085 | 2.261 to below 10.221 | Outside |
| LiF–KF | −1.868 | 7.969 | 2.846 to below 9.345 | Inside by construction |
| NaF–KF | −0.635 | 0 | 1.172 to below 11.441 | Outside |

These are [calculations on existing reference functions](reference_audit.csv), not direct experimental exclusions. LiF–NaF passes at 1176 and 1360 K. Its low-temperature background is extrapolated, and the small 1000 K discrepancy should not be interpreted as a statistically significant rejection. NaF–KF has zero excess heat capacity by construction in the old assessment. The mathematical conclusion is that changing only the two ordering parameters cannot recover all three reference functions. Retaining an independent entropy contribution resolves the NaF–KF limit directly.

### A cross-temperature check without optimization

Once residual entropy has fixed $y$, let $C_*$ denote the residual heat capacity and $H_*$ the enthalpy including $U$, each after subtracting the assigned temperature-dependent background and spectral contributions. For a feasible state the inversion is unique on the positive branch.

$$
J=\frac{T}{v}\left(1-\frac{R y^2 v}{C_*}\right),\qquad
h=Ty-Jm,\qquad
U=H_*+R(hm+Jm^2/2).
$$

Apply the inversion independently at each temperature. A constant-parameter ordering description requires the resulting $(h,J,U)$ to agree across the interval. When the task is to replace the entire background with ordering, leave that background in the target as in the audit.

- LiF–KF recovers $h=57.82$ K and $J=1097.87$ K at all three temperatures, an internal consistency check on the analytic derivatives.
- LiF–NaF would require $(h,J)=(518.58,217.75)$ K at 1176 K and $(345.88,603.01)$ K at 1360 K. Both states pass the pointwise bound, yet one constant pair cannot reproduce the exact old function. These inferred values are diagnostic and are excluded from the parameter record.

For experimental use, propagate joint uncertainties in $G,H,C_p$ and the subtracted contributions before checking consistency. Use local heat capacities here. A measured enthalpy slope over an interval constrains the corresponding model secant and cannot be inserted as an exact local derivative. Entropy inversion is poorly conditioned near either endpoint. Unknown baseline entropy or unassigned vibrational contributions prevent unique inference.

## 3. Use existing molecular knowledge without new trajectories

At fixed nuclear positions a linear polarization model has energy $\tfrac12 p^TAp-p^TE$ for induced dipoles $p$, a positive definite response matrix $A$ and an effective local field $E$. Minimizing gives $-E^TA^{-1}E/2$. This provides a sign and scale for a single configuration. Excess free energy also requires subtraction of the pure references and sampling of configurations. Coulomb interactions, short-range repulsion, dispersion and polarization can all enter the effective energy gap. See [Salanne and Madden](https://arxiv.org/abs/1502.07534) and [the polarizable ion model equations](https://pubs.rsc.org/en/content/articlehtml/2021/cp/d1cp00566a).

| Molecular information | How to use it | Limitation |
|---|---|---|
| Published electronic energies for the same stoichiometry and embedding | Estimate $2Rh$ from a molar energy splitting of two local states at zero collective field | A cluster without its surroundings need not reproduce bulk screening |
| Polarizabilities and ionic separations | Bound induction scales and assess short-range damping | Bond lengths alone do not give the local vector field or $J$ |
| Correlated distortions, energy curvature or susceptibility versus temperature | Constrain $J$ and compare with the independent-state limit | A coordination number alone cannot determine cooperativity |
| Published spectra or vibrational densities of states | Specify the mixed-minus-reference quantum contribution | Reassess the unresolved background to avoid counting the same modes twice |
| Phase equilibria with known pure standards and calorimetry | Separate the entropy reference from the energy offset | Enthalpy alone cannot identify $S_0$ or $\lambda$ |

A useful warning comes from [the FLiNaK neutron scattering and ab initio study, Table 1](https://arxiv.org/pdf/2003.07462#page=5). The partial nearest-neighbor peaks for Li–F, Na–F and K–F from the simulation are 1.84, 2.20 and 2.60 Å, close to the earlier X-ray values. The coordination numbers differ appreciably. At the inherited fixed exponent, the implied Li–K asymmetry is 0.154 from the ternary simulation, 0.052 from the earlier ternary X-ray estimates and 0.084 from the previous binary proxies. [Reproduce the sensitivity](structure.py). These are distinct structural conventions and conditions. Their spread is not a confidence interval. No substitution was made in the reference calculator.

## 4. Parameter records and future evidence

The [reference record](references.py) reproduces the earlier two-state calculator by a change of thermodynamic reference. The [source ledger](../microscopic/sources.md) records the thermochemical and spectroscopic inputs.

| Scope | Active constants | Count |
|---|---|---:|
| LiF–NaF | $U,S_0,C$ | 3 |
| LiF–KF | $U,h,J$ | 3 |
| NaF–KF | $U,S_0$ | 2 |
| Shared composition weight | $\eta$ | 1 |
| FLiNaK entropy | $\lambda$ | 1 |
| **Total** | | **10** |

A previous binary study alone may use its own asymmetry. In a ternary the edge weights must be consistent. Structural exponents of the motif, optical assignments, descriptors and the selection of active terms are model choices. Count any adjusted external input as a parameter and remove another before fitting. The code enforces a ten-coefficient ceiling on declared active constants. It cannot detect a tuned descriptor disguised as external data.

For a new salt leave the pair unconfigured until a reference or independently justified candidate is available. In a configured pair an omitted term is deliberately inactive. New measurements should first test the normalized composition shape, the entropy bound where applicable, and the binary closure identity. Then compare nested parameter sets on the same observations using uncertainties, held-out compositions and temperatures, RMS and worst error. Check the total mixing Hessian, total heat capacity, curve shape and solid competition again for every new parameter set. The earlier stability results cover only the stated original domain and coefficients.

### Reproduce

From this directory with Python 3.10 or later, run the following commands. The regression tests also use the adjacent original calculators.

```bash
python3 -S -m unittest test_liquid -v
python3 -S audit.py
python3 -S structure.py
python3 -S -c 'from references import FLINAK as f; print(f.count, f.values((.465,.115,.42),1000))'
```

The four returned quantities are excess Gibbs energy, excess enthalpy, excess heat capacity and the vector of excess chemical potentials in label order. Energies use J/mol, heat capacities use J/mol/K and temperatures use K. The library does not calculate solid equilibria or certify a new parameter set. No expensive simulation or parameter search is required.

## Microscopic reduction and tests

The [supplement](reduction.pdf) starts from the isothermal–isobaric ensemble. It eliminates constrained electronic response variables and compares two ways a collective displacement can respond to changing composition. It also derives an upper bound for a finite spectrum measured over a temperature interval. The existing ten-parameter reference in liquid.py and references.py remains unchanged.

The bulk alternative acts on the LiF–KF ordering contribution alone. The contact and bulk cases share the same equimolar Gibbs energy, enthalpy and heat capacity. Their composition derivatives can differ even at equal fractions. The ternary extension retains all previous LiF–NaF and NaF–KF interactions. The ternary entropy term is either fixed at its original value or removed in both alternatives. Selecting the exponent or the ternary pattern anew would require an additional model-selection study.

Use Python 3.10+ with NumPy, SciPy and Matplotlib. The PDF build requires pdfLaTeX, Latin Modern and the packages in reduction.tex. Run from this directory.

```bash
bash reproduce.sh
# Numerical analysis and plots only
bash reproduce.sh --no-tex
```

The scripts read the adjacent microscopic/ directory. In the distribution archive run the commands from framework/ after checking the archive manifest from the extracted root. The older study is included as background. Its full reproduction package remains separate.

| Program | Saved tables under results/ | Question |
|---|---|---|
| sharing.py | summary, points, scores, stability | Does the contact or bulk rule describe binary response with unchanged parameters? |
| sharing.py | ternary, coexistence and versions ending in _pairs | Does the result depend on the old fitted entropy term? |
| ternary_check.py | ternary_stability | Is the central total mixing Hessian positive at sampled interior fractions and computed roots? |
| patches.py | patches | What changes when one collective mode acts on finite, independent groups? |
| capacity.py | capacity | What heat can an arbitrary fixed spectrum of a given dimension store? |
| spectral.py | vibration, spectral_cases | Does removing spectral curvature matter if the energy and entropy are preserved at 1000 K? |
| plot_reduction.py | curves, phases.pdf, capacity.pdf | What do the two competing descriptions predict? |

Distances in the phase comparison are predicted minus reference. RMS uses every central value and worst is the largest absolute deviation. Coverage uses only legible scales, without assigning a probability interpretation. The binary comparison uses ten liquidus markers and 25 calorimetric points from the observation columns of microscopic/results/rotor_points.csv. Predictions in that older table are ignored. The 441 inherited fields come from the mean rows of stress.csv. For each row the energy offset follows algebraically from its 1176 K reference enthalpy. The previous study held the Gibbs anchor and composition asymmetry fixed. The ternary comparison uses the seven database rows labeled pair in database_comparison.csv, retaining only assay and reference values. These are not measured liquidus values. See the [source ledger](../microscopic/sources.md) and [original analysis](../microscopic/report.pdf) for calibration overlap and solid phase assumptions.

The temperature grid for ternary_stability has eight values in 732.9–1360 K and composition steps of 0.05, with all fractions strictly positive. Derivatives use independent LiF and NaF fractions with KF as balance. Each model also uses its own coexistence root and seven assay liquidus roots. The smallest Hessian eigenvalue over all sampled states was 9373 J/mol. The grid cannot certify stability at arbitrary compositions.

The projection test in patches.py uses dimensionless synthetic coordinates only. It checks charge conservation against a direct constrained solve. The exact finite-group tests compare a binomial sum with explicit microstates and a Gaussian integral for groups of 2, 4 and 8. A separate test compares the analytic interval bound with two-level scalar optimization and random finite spectra. These checks validate the implementation under its assumptions. They cannot identify a unique microscopic Hamiltonian from the available thermodynamic observations.
