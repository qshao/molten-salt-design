# Mathematical checks on the proposed Gibbs energy

All derivatives refer to a homogeneous liquid at fixed pressure. The unit of amount is the neutral salt formula unit. Sections 1–3 concern LiF–NaF–KF. Sections 4–5 make conditional statements about LiF–KF measurements. Section 6 concerns the separate Rb and Cs transfer calculations. The composition calculations use the open simplex with restricted limits on faces. Stability of an extrapolated liquid does not imply that the equilibrium phase is liquid.

## 1. The correction and its derivatives

Let $D=\sum w_i x_i,\ \pi_i=x_iw_i/D$ with positive fixed $w_i=z_i^\eta$. Use $(a,b,k)=\pi$, $A=ak$, $S=2(1/w_L+1/w_K)$, and $\rho=DSA$. The fixed reference has pair contributions $2(w_i+w_j)x_ix_j F_{ij}/D$ and a term $20RT\lambda x_Lx_N x_K^3$. See the [original potential](../framework/README.md) for pure terms, activation choices and units. The dimensionless ordering contribution is

$$
\phi(T,H)=\frac{J}{2T}m^2-\log\cosh[(H+Jm)/T],\qquad
m=\tanh[(H+Jm)/T].
$$

Here $H$ denotes the ordering field in K, not an enthalpy. Take $H=h r$, where $r=P/P_*$ is the ratio of two expectations using the same temperature-dependent count distribution. For $n$ other opportunities in a neighborhood define

$$
B_n(a)=na(1-a)^{n-1},\quad I_n=n(n-1)ak b^{n-2},\quad
P_n=2+\ell-(1+\ell)[B_n(a)+B_n(k)]+\ell I_n .
$$

The probability of either blocking event is $B_n(a)+B_n(k)-I_n$ by inclusion-exclusion. The marginal open probabilities add to $2-B_n(a)-B_n(k)$. The product of the two open indicators averaged over the *same* neighborhood supplies the joint term. Use $\ell=0,1,4$ for pair, trace and dipole respectively. The normalization is at the mole-fraction point $(1/2,0,1/2)$, for which $a_*=w_L/(w_L+w_K)$. The denominator stays strictly positive. Even the crude bound $\max B_n\le(5/6)^5$ with $n\ge6$ suffices. For fixed $T$ the ratio is smooth to the faces. The pure limits of the extensive correction vanish.

For each end $i=L,K$ the archived histogram $p_i(c)$ is tilted and sampled on a path with probability proportional to

$$
c\,p_i(c)\exp\{\Delta_i(1/T_*-1/T)(c-\bar c_i)\},\qquad
\Delta_i=-T_*^2\alpha_i\bar c_i/\mathrm{Var}_i(c),\quad T_*=783.15\,\mathrm K.
$$

Here $\alpha_i$ is the expansion coefficient of the adopted pure density evaluated at $T_*$. This choice matches the first derivative of the original center count to a fixed-volume density scale. The two sizes are independent and $n=c_L+c_K-2$. This assumption is separate from sharing the set of $n$ labels when computing the two blocking events. Neither the histogram nor the extrapolated density is a direct binary measurement.

The implemented change in $g^E/(RT)$ is

$$
\rho\{B(T)-B(T_a)\},\quad B(T)=\phi(T,hr)-\phi(T,h),
\quad T_a=764.976822\ {\rm K}.
$$

This preserves all chemical potentials at $T_a$. It fixes an entropy reference by hypothesis. Dots below are $\partial/\partial\ln T$. Put $y=(hr+Jm)/T,\ v=1-m^2,\ s=1-Jv/T$. The positive field and concavity of $\tanh y-m$ on $m\ge0$ give one stable positive solution and $s>0$. The envelope derivative is $\partial_H\phi=-m/T$. Thus the ordered enthalpy and heat per mole of responding pairs are

$$
H_o=-R[h(r-\dot r)m+Jm^2/2],\qquad
C_o=R\frac{v}{s}(y-h\dot r/T)^2+\frac{Rhm}T(\ddot r-\dot r).
$$

Take the difference from $r=1$ with both derivatives zero and multiply by $\rho$. In particular temperature-dependent sampling contributes to both derivatives. Anchoring the *energy* without the factor $T/T_a$ would change the enthalpy. The code checks these identities against numerical differentiation of the full chemical potentials.

## 2. Continuous lower bound on composition curvature

The [earlier certificate](../coordination_response/certificate.md), sections 2, 5 and 6, supplies three ingredients used again here. The ideal norm of a tangent $u$ is $\sum u_i^2/x_i$. A unit tangent in that norm gives $D\sum(\delta\pi_i)^2/\pi_i\le W=\max w_i$ after the weighted change of variables. For any smooth $f$ the second variation of its perspective $Df(\pi)$ is $D\delta\pi^T f''\delta\pi$. This follows since $D$ is linear and $D\,\delta^2\pi=-2\delta D\,\delta\pi$.

Work from now on with unit ideal norm in $\pi$. The baseline pair loss in the original norm is bounded by $B_0 b(1-b)$ by completing the square in the Li displacement. The two covering boxes, their $B_0$ and the actual interval upper bounds are in [cage_boxes.csv](results/cage_boxes.csv). The inherited calculation uses monotone enclosures of $F_{ij}/(RT)$ on 4 K cells and of its extrema in $U,h,J$. In particular the Li–K entry is negative, and the completed-square loss is convex in that entry. The code checks the endpoints. The ordering susceptibility obeys $0\le H\,\partial_Hm<0.32$ on the stable branch, and the ternary term consumes less than 0.14 in the original norm. [envelope.py](../coordination_response/envelope.py) recomputes each estimate with the same fixed descriptors. The two boxes need cover only the 441 inherited cases.

For the field correction write $z_n=P_{*,n}-P_n$, $L=\sqrt{ak(1-a)(1-k)}$ and $d_i=\partial_iP_n$ in the coordinates $a,k$ with $b=1-a-k$. Then

$$
\begin{aligned}
V&=A(a+k-4A),\\
V_p&=ab d_a^2+kb d_k^2+A(d_a-d_k)^2,\\
C&=A[(1-2a)d_a+(1-2k)d_k].
\end{aligned}
$$

These are the norm squares and inner product of the two centered categorical gradients of $A$ and $P_n$. Consequently $\delta^2 A\in[-A-L,-A+L]$ and $2\delta A\,\delta P_n\in[C-\sqrt{VV_p},C+\sqrt{VV_p}]$. Both follow by diagonalizing $uv^T+vu^T$. Also $(\delta a)^2\le a(1-a)$ and similarly for $k$.

For a signed Hessian $Q$ of $P_n$, bound its upper quadratic form by

$$
E(Q)=\max(Q_{aa},0)a(1-a)+\max(Q_{kk},0)k(1-k)
+\max[0,Q_{ak}(L-A),-Q_{ak}(L+A)] .
$$

In units $h/(TP_*)$ valid upper bounds on the loss from the direct correction and its negative are respectively

$$
\begin{aligned}
U_n={}&\max[0,z_n(L+A),-z_n(L-A)]+\sqrt{VV_p}+C+A E(Q)+0.32 A V_p/P_n,\\
V_n={}&\max[0,z_n(L-A),-z_n(L+A)]+\sqrt{VV_p}-C+A E(-Q).
\end{aligned}
$$

Indeed $B$ is the expectation of $z_n$ times a common multiplier between zero and $h/(TP_*)$ by the mean value theorem. $\delta B$ uses the common multiplier $-mh/(TP_*)$. In $\delta^2B$ the extra negative susceptibility term costs at most $0.32(\delta P)^2/P$ in these units. Use $(\mathbb E\delta P_n)^2/\mathbb E P_n\le\mathbb E[(\delta P_n)^2/P_n]$ by weighted Cauchy–Schwarz. This argument does not average the nonlinear spin free energy over neighborhoods.

For $p_0=\min_nP_{*,n}$, [cage_bound.py](cage_bound.py) subdivides the weighted triangle and encloses

$$
\frac12 B_0b(1-b)+\frac{WS h_{\max}}{732p_0}U_n,\qquad
\frac12 B_0b(1-b)+\frac{WS h_{\max}}{T_a p_0}V_n.
$$

The equal split only allocates arithmetic bounds. Each inequality holds for every count and both coefficient boxes, so each can be averaged with its own probabilities at its own temperature. Exchange symmetry allows half the triangle. Loss limits and lower bounds in units of the ideal entropy Hessian are

| Law | First loss | Second loss | Ternary limit | Retained fraction |
|---|---:|---:|---:|---:|
| Pair | 0.395 | 0.365 | 0.140 | 0.100 |
| Trace | 0.410 | 0.385 | 0.140 | 0.065 |
| Dipole | 0.449 | 0.406 | 0.140 | 0.005 |

The reported constants round the guaranteed margins down algebraically from strict upper bounds. See [subdivision results](results/cage_paths.csv). The small dipole margin reflects a conservative enclosure. A single calculation at a central point cannot certify the grid.

## 3. Heat and the temperature-dependent ternary controls

The baseline pure average exceeds 64 J/mol/K. The two vibrational differences together exceed −2 per unit pair, and $\rho\le WS/4<2$. The Li–Na background heat and the ordering square are nonnegative. Let $d_1,d_2$ bound the half absolute sums of the first and second log-temperature derivatives of the count probabilities. [field_bound.py](../coordination_response/field_bound.py) uses a 256-cell interval cover. Since each derivative sums to zero, it acts on a bounded observable by at most $d_i$ times its range. For $M=2+\ell$, the ranges of $P_n,P_{*,n}$ are bounded by $M,M-p_0$. Differentiate $P_*r=P$ twice to get

$$
r_{\max}=M/p_0,\quad d=\{M+r_{\max}(M-p_0)\}d_1/p_0,\quad
d'=\{\left[M+r_{\max}(M-p_0)\right]d_2+2d(M-p_0)d_1\}/p_0.
$$

Thus $C_p>60-(WS/4) R h_{\max}(d+d')/732$ in J/mol/K. The worst box floors exceed 52.53, 51.81 and 50.98 for pair, trace and dipole. The proof also holds for a frozen distribution on the same support, where $d_1=d_2=0$. Changes to the support require a fresh proof.

For the triangle or ring define $f(z)=\ln(1+\tanh^n z)$, $z=J/(2T)$ and $w=f(z)/f(z_0)$ with $T_0=732.9$ K. For an isolated ferromagnetic Ising cycle the high-temperature expansion of the trace contains only the empty set and the entire loop after single-bond factors are removed. Every other selected edge subset has a vertex of odd degree. The normalized log of this remaining factor is the hypothesis, with the edge energy fixed by the two edges per site. The assignment of a number of edges to a mixed environment remains unverified.

The ternary contribution to curvature is scaled by $0<w\le1$ on the adopted domain. For its heat use $\dot w+\ddot w=z^2 f''(z)/f(z_0)$ and $\max(x_Lx_N x_K^3)=0.00864$. [extra_bounds.py](extra_bounds.py) encloses the absolute heat correction over both boxes with 512 cells each. The trace floor exceeds 51.33 for the triangle and 48.98 for the ring. These statements use interval arithmetic with mpmath.iv at 30 decimal digits, the inherited scalar widening of $10^{-11}$ for external constants and explicit inequalities enforced by Python assertions. Run without optimization flags. The numerical shape scans are a separate finite test. No analogous full-domain guarantee is made for Rb, Cs, the inverse reconstruction or the sodium-interruption hypotheses.

## 4. A lower bound on the required calorimetric response

Use $A=1121,\ B=1176,\ C=1360$ K in this section, $x=x_{\rm LiF}$, $x_0=0.0971$, $x_c=0.5229$, and $H=\Delta H_{\rm mix}$. At any given state assume temporarily that the true enthalpy lies between its tabulated or plotted value minus and plus one half-width. This deterministic envelope makes no assertion about coverage. Let $L_T(x)$ and $U_T(x)$ denote its endpoints.

The two smallest plotted fractions at $B$ are $x_1,x_2$ in increasing order. A decreasing $H_B$ only between $x_0$ and $x_1$ gives $H_B(x_0)\ge L_B(x_1)$. Thus the first interval mean of $C_p^E$ must exceed 10.44 J/mol/K. With local convexity between $x_0$ and $x_2$, extend the measured chord to the left and use the most favorable endpoints. At $C$, interpolate from pure KF to the smallest plotted fraction $x_3$. This gives

$$
L=L_B(x_1)+(x_1-x_0)\frac{L_B(x_1)-U_B(x_2)}{x_2-x_1},
\qquad
U=\frac{x_0}{x_3}U_C(x_3).
$$

Then $\bar c_e\ge [L-U_A(x_0)]/(B-A)$ and $\bar c_l\le[U-L]/(C-B)$. The bounds are 10.713 and 1.571 J/mol/K. At $x_c$, the upper interpolated enthalpy on the adjacent $B$ chord and the lower $A$ value give $\bar c_e\le7.609$. These two curvature restrictions refer only to the stated neighborhoods and temperature slices. **Gibbs convexity alone does not imply them.** The early KF-rich response would exceed the central value, even though it has to vanish at pure KF. By the composition mean value theorem a derivative of the early interval mean must exceed 110 J/mol/K per unit LiF fraction somewhere between 0 and 0.0971. That derivative is a difference of partial heat capacities for the interval.

If $H''(x)\ge-M$, apply the same inequalities to $H(x)+Mx^2/2$. For the first bound subtract $M(x_1-x_0)(x_2-x_0)/2$ and for the second add $M x_0(x_3-x_0)/2$. [caloric_bound.py](caloric_bound.py) widens coordinates, ordinates and lengths independently in the conservative direction for a reading sensitivity test. At fixed composition, for differentiable $C_p^E$, the difference between adjacent means cannot exceed $(C-A)/2$ times $\sup(-\partial_T C_p^E)$, by averaging the derivative inequality over both intervals. The one-width limit thus requires a decline rate of at least 0.0765 J/mol/K² somewhere. All these inferences depend on measurement comparability, including standard states, temperature assignment and sample state.

## 5. Why a collection of small, independent excitations is a poor repair

The following is a derivation for this study. The starting point is the [canonical partition function](https://www.damtp.cam.ac.uk/user/tong/statphys/statmechhtml/S1.html). At a fixed composition, assume the entire excess heat, or a specified residual after subtracting a known contribution, is a **nonnegative sum** of independent, fixed-population domains. For each domain let $\epsilon_i$ be fixed enthalpy levels in kelvin above the ground level and $w_i$ temperature-independent positive statistical weights. With $s=1/T$, probabilities proportional to $w_i\exp(-s\epsilon_i)$, mean $m$ and variance $V$, one has

$$
-\frac{dm}{ds}=V,\quad \frac{dV}{ds}=-\langle(\epsilon-m)^3\rangle\le mV.
$$

The inequality uses $(\epsilon-m)^3\ge -m(\epsilon-m)^2$. A zero variance domain adds no response. The enthalpy increase on heating is $R\int V(s)\,ds$ in the direction of decreasing $s$, taking positive integration length. Domain amount factors cancel in ratios.

**Energy span.** If every domain has span at most $q$ K, $d\ln V/ds\le q$. Relative to $s_B$ this bounds the earlier variance above and the later variance below using the same exponential. Integrating yields

$$
\frac{\bar c_e}{\bar c_l}
\le \frac{C-B}{B-A}
\frac{\exp[q(1/A-1/B)]-1}{1-\exp[-q(1/B-1/C)]}.
$$

Positive sums preserve this upper bound. At $q=0$ use the limit $C/A$. A ratio of at least 6.81768 requires some span of at least $214.44$ kJ per mole of domains. This number is a bound on the *full spectrum* of at least one domain. It is neither an activation barrier nor a measured bond energy.

**Internal statistical weight.** Normalize ground-state weight to one and bound total weight by $N$. With $y_i=s\epsilon_i$, for any $w\ge0$ the maximum of $(y-w)e^{-y}$ on $y\ge0$ is $e^{-w-1}$. Consequently $sm\le w$ whenever $(N-1)e^{-w-1}\le w$. The smallest such $w$ is $W_0((N-1)/e)$, with $W_0$ the real principal Lambert function. Hence $d\ln V/ds\le w/s$. Integration now gives

$$
\frac{\bar c_e}{\bar c_l}\le
\frac{C-B}{B-A}\frac{(B/A)^{1+w}-1}{1-(B/C)^{1+w}} .
$$

The right sides increase with the assumed caps, since their integrands increase on the earlier side and decrease on the later side relative to the boundary value. Inversion by scalar bracketing is a bound calculation. It supplies no model coefficient. The one-width ratio requires at least $1.52\times10^{11}$ in total relative weight in some domain. A positive sum of independent two-state units each with equal statistical weights remains subject to the $N=2$ bound, however many copies are used. A *single coupled domain* of 13 binary degrees of freedom with equal microscopic weights would have at most $2^{13}$ states and a ratio bound of 2.121. The count comparison is illustrative since a cation count is not a known bound on microscopic degeneracy.

**Limits.** If the required early and late means are $a,b$, adding a negative flat background $-D$ requires $a+D\le r(b+D)$ where $r$ is the allowed ratio. A purely late negative contribution of mean magnitude $D$ instead requires $a\le r(b+D)$. See [levels_sizes.csv](results/levels_sizes.csv). Excess heat is a difference from pure references. Neither nonnegativity nor independence is automatic. Cooperative response, signed subtraction, variable populations, temperature-dependent levels and systematic experimental differences all evade the conclusion. The two inequalities bound different properties, and their limiting domains need not coincide. A multiplier of 1.5 on widths reduces the necessary span to 12.87 kJ/mol. The bound does not certify attainability. No thermodynamic evidence for a particular electronic or quantum mechanism follows.

## 6. What changes when a thermal term is transplanted to RbF or CsF

Let $x$ be LiF fraction, $g$ molar liquid Gibbs energy in the same reference as solid $j$, and $a_j$ its LiF stoichiometry. In these tests $a_j=1,0,1/2$. The compound uses a **per mole of mixed salt** basis, or half a mole of the double-salt chemical formula. Define
$$
D_j=g+(a_j-x)g_x-g_{s,j},\qquad L_j=D_j-T(D_j)_T .
$$

### Tangents at a junction

On a simple saturation branch $D_j=0$, differentiation gives
$$
T_j'(x)=T(a_j-x)g_{xx}/L_j.
$$

This also proves the terminal monotonicity used by [phase_limits.py](phase_limits.py) when $g_{xx}>0$ and the partial latent heat is positive. Suppose a thermal addition is given up to an arbitrary smooth entropy change $Tq(x)$. If both the location and the two nonzero slopes are to be preserved at a junction of terminal $i$ and compound $c$, the ratios $r_i=L_i^{new}/L_i$ and $r_c=L_c^{new}/L_c$ must equal the same positive curvature ratio. They are independent of $q$. For positive ratios the unavoidable maximum of the absolute log slope errors is at least $|\ln(r_i/r_c)|/2$. A change in solid compound enthalpy alone would have to satisfy
$$
\Delta H_{s,c}=L_c^{new}-r_i L_c.
$$
The two junction temperatures need different shifts even with the same compound. The difference divided by the temperature separation is a necessary *mean change* of the compound heat capacity for a smooth standard. At a phase transition an enthalpy jump would enter that balance. None of these shifts are measured solid properties. [invariant_test.py](invariant_test.py) verifies the old slope against root differences and each latent heat against independently differentiated enthalpy.

### Obstruction along the entire compound branch

For fixed solids and a fixed old curve $T(x)$ write $Y(x)=\delta g(x,T(x))/T(x)$, including the entropy freedom. At a retained contact the partial composition derivative obeys $Y+(a-x)\partial_x(\delta g/T)=0$. The total derivative includes the additional term $-\delta H\,T'/T^2$. Therefore
$$
\left(\frac{Y}{a-x}\right)'=-\frac{\delta H\,T'}{T^2(a-x)}
=-\frac{\delta H\,g_{xx}}{TL}.
$$
At either junction the two contact equations force $Y=0$ and its partial composition derivative to vanish. Where the branch crosses $x=a$, $Y=0$ and the quotient has a common smooth limit. If $\delta H$ has one strict sign along a stable branch with positive $L$, integration cannot give zero. The sign in the transfer examples was checked on successively refined grids. [integral.csv](results/integral.csv) records the defect in J/mol/K. The identity is exact. The tabulated integrals are numerical.

### Two endpoints alone can conflict

For each specified junction, the two contact equations determine $q$ and $q'$ regardless of the extension between them. In [tangent_gaps.py](tangent_gaps.py) solve $q+(a_j-x)q'=-D_j^{new}/T$ at each endpoint before the entropy change. For left and right liquid compositions $l<r$, compare the resulting homogeneous liquid at a common temperature with both tangent lines. Strict convexity requires both
$$
g(r)-g(l)-(r-l)g_x(l)>0,\qquad
g(l)-g(r)+(r-l)g_x(r)>0 .
$$
A negative value rules out **any** intervening convex liquid with those boundary values. Positivity of the two numbers is a necessary test only. In LiF–RbF the first gap at the historical left junction is −11.84 J/mol. An outward 0.5714 K shift per endpoint just closes this particular gap. Other temperatures can still fail.

### A constructive sensitivity test

Set the target terminal branch to the old one plus $\delta_i[(a_i-x)/(a_i-x_i)]^2$. With the old pure endpoint and initial slope preserved, let $d(x)=D_i^{new}(x,T(x))/T(x)$ on this branch. Integrate $[q/(a_i-x)]'=-d/(a_i-x)^2$ outward from the junction. Obtain $q'$ from the contact equation and $q''$ from the required slope using the new $L_i$. Join these endpoint triples by a degree-five Hermite polynomial. Check local convexity across temperatures, competing solid drives and the branch for the compound. [reconstruction.py](reconstruction.py) stops 0.001 short of the pure endpoints, checks 41 temperatures and repeats the key cases with doubled resolution. The two nominal RbF junctions shifted by 2 K in opposite directions admit a numerically stable example. This inverse boundary construction imposes the old phase information, so it has no status as a separate predictive model.

## 7. Independent check of the three-temperature design

With one enthalpy zero, put $Q=Y_B-pY_A-(1-p)Y_C$, where $p=(C-B)/(C-A)=184/239$. Then $Q=55(184/239)(\bar c_e-\bar c_l)$. Twice differentiable reference enthalpy with $|Y''|\le L$ contributes at most $L(B-A)(C-B)/2$ in magnitude by linear interpolation. Even a large constant offset and constant heat baseline both vanish. For covariance $\Sigma$, propagate $v\Sigma v^T$ with $v=(-p,1,p-1)$. For bounded individual errors use $\sum |v_i|b_i$.

A separate check in test_consistency.py enumerates every chord across the full composition interval including pure endpoints. For upper endpoints $U_i$ of the enthalpy intervals at each temperature, the lower convex envelope of the points $(x_i,U_i)$ gives the greatest convex function below those endpoints. Its value at a data point is the minimum over all straddling chords including that point. Thus the lower limits must lie at or below every such chord. This is also sufficient for convex piecewise linear interpolation within the intervals. Test the two extreme feasible enthalpies at the target fraction by inserting the candidate as a singleton interval. The one-width global bound on Q is 387.103 J/mol versus 387.075 using only the stated local chords. At 1.25 and 1.5 widths the global bounds are 208.356 and 29.608 J/mol. The hotter center values alone admit convex interpolation. This says nothing about the curvature between measured points without the added shape assumption.
