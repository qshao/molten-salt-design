# Theory and audit trail

## Contact thermodynamics

Use formula moles in LiF, NaF, KF and CsF order. Write $g=g_{\rm pure}+RT\sum_i x_i\ln x_i+g^E_{\rm bg}+Q$. The trace and response-off backgrounds retain the ten liquid coefficients and pure, crystal and vapor conventions in [Study 29](../statistical_network/theory.md). The shell construction adds no adjustable coefficients. Choices of kernel, contact number, weights, projections and historical data sources are structural assumptions. Retrospective comparison of those choices can favor a chance improvement.

For a shell of $Z$ contacts, $p_i=w_ix_i/(w\cdot x)$, with either $w_i=1$ or the relative odds $(4,6,8,10)$. We count one shell per F. The latter weights impose a composition-dependent *relative* contact inventory. They do not impose absolute coordination numbers or allow the number of shells to vary. A multinomial distribution for the counts $n$ gives $\pi_a=d_a\prod_i p_i^{n_{ai}}$ with $d_a=Z!/\prod_i n_{ai}!$. For angular terms use three unordered opposite pairs on an octahedron, multiplying by axis permutations and two orientations per unlike pair. Summing degeneracies gives $4^Z$.

Define
$$F=\min_{P}\left[\sum_a P_a E_a(T)+RT\sum_a P_a\ln(P_a/\pi_a)\right],
\qquad \sum P_a=1,\quad \sum P_a n_a=Zp .$$

The solution uses $P_a\propto\pi_a\exp[-E_a/(RT)+d\cdot(n_a-Zp)]$. Fix one multiplier to zero and solve the other moment equations using the covariance as Jacobian. The Hessian in the independent coordinates is positive definite in the interior because all counts remain possible. Absent species are removed first. Only derivatives along the active face enter these tests. Global conservation here means an exact ensemble mean for every cation contact fraction. Different overlapping shells do not have to fit on one realizable ionic network.

The free control drops the mean constraints. The random control sets $P=\pi$. Hence $F_{\rm free}\le F_{\rm balance}\le F_{\rm random}$ before binary subtraction. For nonnegative energies with zero pure states the conserved solution also satisfies $0\le F\le RT(Z-1)H_{\rm Shannon}(p)$ by choosing only pure states with probabilities $p_i$. Neither ordering necessarily holds after projection.

## Kernels and scales

Set $f=n/Z$ and use atomic units internally, with $E_h=2625499.64$ J/mol. Distances $r_i$ are 1.96, 2.31, 2.69, 3.04 Å converted to bohr. Fluoride polarizabilities $\alpha_i$ are 7.8, 9.6, 10.7, 11.8 and cation values $a_i$ are 0.3, 1.1, 5.5, 16.3 in cubic bohr. Repulsive curvatures $K_i=E_h A_i b_i^2\exp(-b_i r_i)$ are inherited from [symbolic28](../entropy_transfer/symbolic28.py). [Salanne et al., Tables III and IV](https://arxiv.org/pdf/1204.1427) provide the polarizabilities and wall constants. Using these pure-melt inputs in local mixed environments and continuing them in temperature are approximations.

For a scalar deformation,
$$E=\min_q\frac12\sum_i f_i k_i(q-q_i)^2
=\frac{\sum_{i<j} f_i f_j k_i k_j(q_i-q_j)^2}{2\sum_i f_i k_i}.$$
The minimizing $q$ is the stiffness-weighted mean. An average over contacts defines one collective mode per shell. The model does not multiply this by $Z$.

| Kernel | Assumption |
|---|---|
| shared | $q_i=\alpha_i/r_i^2$, $k_i=E_h/\alpha_i$. Scalar preferred induced displacement under a unit contact field. This penalizes incompatible magnitudes. |
| fixed | Replace stiffness by $E_h/\bar\alpha$ while retaining the same preferred values. |
| cloud | $q_i=\alpha_i^{1/3}$, $k_i=E_h/\alpha_i$. Dipole stiffness is used as a radial stiffness scale, an unverified approximation. |
| wall | $q_i=r_i$, $k_i=K_i$. Strong confinement stress using only short-range repulsion. |
| pair | $\sum_{i<j}W_{ij}n_i n_j/[Z(Z-1)]$. Take $W_{ij}=4 H^E_{ij}(1/2,900\,{\rm K})$ from the frozen background. These values are derived from the same ten coefficients and remain fixed throughout the scenario sweep. |
| vector | Minimize the energy of one induced dipole in the vector field. The minimum is $-E_h(\sum_i f_i/\alpha_i)^{-1}\sum_{\rm axes}(r_i^{-2}-r_j^{-2})^2/2$ for opposite pairs $i,j$. |
| uniform | Use $\bar\alpha$ in place of the harmonic mean in the vector term. The two vector controls omit short-range damping and neighboring dipoles. |
| charge | Neutral bond response described below. |
| vib | Three isotropic harmonic modes above their classical limit as derived below. |

The combined model adds shared, charge and vib **inside** the partition. The additional wall and vector combinations are stress cases. The same electron density can contribute to multiple kernels. Their sum has no independent microscopic calibration and may double count relaxation.

### Neutral charge transfer

For each contact use a transfer $u_i$ and the opposite central charge $-\sum n_i u_i$. With $s_i=a_i/r_i^2$, $s_F=(\sum f_i r_i^2/\alpha_i)^{-1}$ and $v_i=1/r_i$, minimize

$$E/E_h=\sum_i n_i[u_i^2/(2s_i)-v_i u_i]+(\sum_i n_i u_i)^2/(2s_F).$$

The solution is $u_i=s_i[v_i-\sum_j n_j s_jv_j/(s_F+\sum_j n_j s_j)]$. This is a positive quadratic response with a negative relaxation energy. The softness follows from identifying the induced dipole with charge times distance. It is a proxy for a susceptibility, without measured electronegativities, explicit charge-transfer integrals or separately conserved cation coordination networks. The largest contact magnitude is below 0.038 electron for the enumerated shells. These are hypothetical transfers. The driving potential and neutralizing center are defined in one fixed electrostatic convention. The energy used in all kernels has its pure-shell interpolation subtracted before equilibration.

### Bound on the quantum vibrational excess

Let $y_i=\Theta_i^2=(E_h/R)^2 ZK_i/(3E_h m_F)$ where $m_F=18.998403\times1822.88849$ electron masses. This is the isotropic trace of a radial spring tensor with stationary cations. Take $y=\sum f_i y_i$ and $u=\sqrt{y}/(2T)$. The three-mode quantum correction is $b(y)=3RT\ln(\sinh u/u)$. It has enthalpy $3RT(u\coth u-1)$ and heat capacity $3R[(u/\sinh u)^2-1]$. Pure subtraction removes the leading term linear in $y$.

The Euler product for $\sinh u/u$ gives $b=3RT\sum_{m\ge1}\ln[1+y/(4\pi^2m^2T^2)]$. Consequently $0\le-b''(y)\le R/(480T^3)$ since $\sum m^{-4}=\pi^4/90$. Taylor's inequality and the variance bound for a bounded variable give

$$0\le b(y)-\sum f_i b(y_i)\le R\,(\max y_i-\min y_i)^2/(3840T^3).$$

This is at most 0.657 J/mol for the tested $Z\le8,T\ge651.75$ K. The change in any variational shell free energy from adding this term is between zero and that bound $B$. For projected $Q$, the change is bounded in magnitude by $B\max(1,\sum_{i<j}a_{ij})$ with the weights below. This does not bound partial derivatives. It does not apply to classical entropy, nonadditive force constants, changes in the electronic ground state, or anharmonicity.

## Derivatives and mixing rules

For $h_a=E_a-T E_a'$ and $c_a=h_a'$, stationarity gives $H=\langle h\rangle$ and
$$C_p=\langle c\rangle+
 \frac{\operatorname{Var}(h)-\operatorname{Cov}(h,n)\operatorname{Cov}(n,n)^+
 \operatorname{Cov}(n,h)}{RT^2}.$$
The superscript plus denotes the inverse on the independent subspace. The free case drops the covariance subtraction and the random case drops the variance as well. Before projection the tangent gradient with respect to $p$ is $RTZ d$ for balance, $-RT\langle n_i\rangle/p_i$ for free and $\langle n_i E\rangle/p_i$ for random, up to an additive constant. Chain differentiation includes contact odds.

Write $Q=F(x)-\sum_{i<j}a_{ij}F(u_{ij})$, with opposite species fractions adding to one on each edge and absent pairs omitted.

* Köhler takes $a_{ij}=(x_i+x_j)^2$ and $u_i=x_i/(x_i+x_j)$.
* Muggianu takes $u_i=(1+x_i-x_j)/2$ and $a_{ij}=x_i x_j/(u_i u_j)$.

Both satisfy $a_{ij}u_i u_j=x_i x_j$. This proves exact cancellation for any mean that is a quadratic sum of pairs, including the fixed-stiffness random case with $p=x$. Each full developed model keeps the older binary edges. A correction on top of the trace background can double count multicomponent effects already represented in that background. The off branch tests removal of the older induction term.

Partial shifts are $Q+\partial_i Q-x\cdot\nabla Q$. The code uses analytical composition derivatives. Small centered temperature differences of the partial shifts are used only for partial enthalpy and heat in the phase wrapper. A 16-node Chebyshev approximation accelerates upper-curve bracketing, with direct evaluation of every final maximum drive. The grid curvature is the smallest eigenvalue of the total constrained composition Hessian relative to its ideal part. It uses centered differences of chemical potentials with step $10^{-5}$. Grid positivity gives no global convexity guarantee.

## Necessary conditions for first liquid

Use the same pure-liquid gauge and competitor set as [Study 29](../statistical_network/theory.md). Denote by $\ell(x,t)$ the liquid Gibbs energy of mixing including ideal entropy. Each solid support plane $s_t$ passes through solids whose positive amounts span all five feeds. If these solids are the equilibrium all-solid assemblage and the bath remains all solid through $t$, then $D_t(v)=\ell(v,t)-v\cdot s_t\ge0$ for each trial $v$. The inherited code checks the terminal branches, competing phases and feasibility. Additional stable solids outside the tested assemblages can change this condition.

For homogeneous liquid at composition $x$ the margin against solid $j$ is $M_j=g_j^s-\nu_j\cdot\mu^l(x)$ in a consistent gauge. Each margin must be nonnegative. Pure LiF, KF and CsF and stoichiometric LC are tested at $X$. The high bath also uses NaF. Trial $V=0.965X+0.035e_N$. Pressure is monotone in $m=\mu_{\rm CsF}^{E}$ with activity $a=0.043\exp(m/RT)$ and $P=P_1a+2P_2a^2$. Inversion gives $-7192.58\le m\le-6676.61$ J/mol.

A nonnegative combination of necessary margins must itself be nonnegative. The vector of margins for a liquid case, an archived path and a crystal choice is additive in those three contributions. The path shock is the common difference from the central ordering term with all new kernels held fixed. For the prior reference controls the Cartesian enlargement also allows the zero shock. Taking separate maxima of the weighted vectors gives an upper bound on every combination and every fixed convex average. Only the weights of inequalities are chosen by linear programming. No liquid parameters or model averaging weights are optimized. The full set includes a historical 17-coefficient comparator solely to enlarge the exclusion class.

For an independent calculation, [audit30.py](audit30.py) directly reconstructs the seven margins in the order $D(V),M_L(X),M_K(X),M_{LC}(X),M_N(B),M_K(B),m_{\max}-m$ and uses the integer weights in [integer.csv](results/integer.csv), divided by their sum. The two calculations share the underlying material functions. Rounding can weaken a bound, so the integer results are explicitly recomputed. No optimizer is required for this check. These are numerical certificates for the finite library. They exclude fixed convex averages only under the specified hypotheses. A nonnegative upper bound does not establish feasibility. An adaptive population law, different solids or a reinterpretation of an experiment requires a fresh test.
