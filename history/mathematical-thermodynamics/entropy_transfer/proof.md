# Mathematical audit of the molten-fluoride transfers

The amount basis is one mole of neutral salt components, including for a compound. On a binary let $x$ be the light salt fraction. $R$ is in J mol$^{-1}$ K$^{-1}$. Pure liquids are the activity standards. Standard states and metastable continuations belong to the mathematical model. No microscopic inference follows solely from a fit to a macroscopic response.

## 1. A single generator for the heavy edges

For Rb and Cs let $H_0(x)$ and $b(x)=-S_0(x)$ be the historical enthalpy and entropy cost functions in [heavy_transfer](../coordination_response/heavy_transfer.py). The 1987 Cs cost is zero. Define $P=H_0(x)/H_0(1/2)$. Given an additional entropy cost $q(x)$, a thermal free energy $f(T)$, its enthalpy $u=f-Tf'$ and heat $c=u'$, let $n\ge 0$ be a mode factor. The H-profile proposal is

$$
 \frac{G^E}{T}=P(x)F(T)+b(x)+q(x),\qquad
 F(T)=\frac{H_0(1/2)}{T}
 +n\left[\frac{f(T)-u(T_h)}{T}
 -\frac{f(T_b)-u(T_h)}{T_b}\right].
$$

Then $H^E=P H_m$, $H_m=H_0(1/2)+n[u(T)-u(T_h)]$, $C_p^E=P n c$. Thus $G^E(T_b)$ and $H^E(T_h)$ carry different information. Every temperature derivative includes the integration terms. The historical pairs $(T_b,T_h)$ are (743.15,1171.15) and (767.15,1024.15) K. Preserving the old equimolar gap to the line compound at the lower temperature **does not set the gap to zero**. It is +88.465 and −1.310 J/mol respectively for liquid minus compound. For Rb the extrapolated equality of compound and equimolar liquid is hidden by the LiF primary field.

For the order variable $m$ in the direction of a field let $y=(h+Jm)/T$ and put

$$
 \frac{f}{R}=\frac{Jm^2}{2}-T\ln Z(y),\quad
 m=\partial_y\ln Z,\quad v=\partial_y^2\ln Z,\quad
 u=-R(hm+Jm^2/2),\quad
 c=R\,\frac{y^2v}{1-Jv/T}.
$$

These equations follow by stationarity and implicit differentiation. $Z=\cosh y$ or $\sinh(y)/y$ for the normalized Ising or continuous unit-vector projection. For finite positive field and ferromagnetic $J>0$ a positive projection is favored over its negative. The right side of the fixed point is increasing and strictly concave for positive $y$, starts above zero at $m=0$ and is below one at $m=1$. Thus the solution is unique and stable with $1-Jv/T>0$. For the vector case strict concavity follows from $\sinh^3 y>y^3\cosh y$. The coefficient of $y^{2k+1}$ in $\sinh^3 y$ times $(2k+1)!$ is $(3^{2k+1}-3)/4$. It equals $(2k+1)2k(2k-1)$ at $k=1,2$ and exceeds it thereafter by induction. Both models have $v>0$.

The axial kernel includes the two archived oscillator differences, each with heat $R[B(\theta_1/T)-B(\theta_2/T)]$, $B(z)=[z/(2\sinh(z/2))]^2$. The signs are new minus reference. $B$ decreases, with $0<-B'(z)\le z/6$ from $\coth w-1/w \le w/3$ (multiply by $w\sinh w$ and expand). For all axial contributions to the 78 checks the unscaled $T$ is within [650,1450] K. The first oscillator difference is positive. The second subtracts at most $(465^2-391^2)/(12\cdot650^2)<0.013$ in units of $R$. From the fixed point at the limiting temperatures, $0.15<y<1.7$, decreasing with temperature. The minimum of $(y/\cosh y)^2$ on that interval is at an endpoint by the sign of $1-y\tanh y$ and exceeds .021. Division by $1-Jv/T\le 1$ only increases the spin term. This proves positive heat for these mixtures of the two kernels.

A change of energy scale $s>0$ uses $f_s(T)=s f(T/s)$, $u_s=s u(T/s)$, $c_s=c(T/s)$. At high $T$ the heat coefficient of $1/T^2$ scales by $ns^2$, including the fixed bands if scaled together. Holding this factor at the descriptor value $A$ gives $n=A/s^2$. The proxy $Q_i=\alpha_i (Z_i^*)^2/r_i^4$ uses the induced-dipole energy scaling with field squared. The variance budget is proportional to $(Q_i-Q_{\rm Li})^2 w_i/(w_i+w_{\rm Li})$, with $w_i=\sqrt{z_i}$ and $z_i$ the archived coordination descriptor, and normalized to KF. In the root variant $s$ is the square root of the relative contrast. Such a split requires an assumption connecting a harmonic energy scale and a variance. The numerical success of the split cannot identify that assumption. The induced energy prefactor, Born charges from pure crystals and a classical order variable do not determine fluctuating ionic charge in a melt.

## 2. Entropy and contact matching

The classical Gaussian integral over one coordinate with quadratic energy $kq^2/2$ gives a cost $(RT/2)\ln k$ up to constants. For two environments with ratio $r$ sampled at fractions $p,1-p$, arithmetic averaging of stiffness before integration rather than averaging the free energies costs
$$
 \frac{RT}{2}L_r(p),\qquad L_r=\ln[p+(1-p)r]-(1-p)\ln r.
$$
Averaging compliance gives $-L_{1/r}$ instead. The axial case uses two transverse and one longitudinal term. For finite $m$ independent sites take the expectation of $L$ at a binomial fraction. These are limiting closures for a heterogeneous shell. Replacing the stiffness ratio by a ratio of susceptibilities, volume, or inverse restoring energies is a physical hypothesis. A positive electronic response alone specifies neither stiffness nor the number of modes.

A site measure has $V=ax+b(1-x)$, $p=ax/V$, $d=2V/(a+b)$. For Cs the cost is $d R(A L_r-C L_{1/r})/2$. For Rb the old cost remains and
$$
 q=nP(1-2p)^2 [xB(T_{\rm Li})+(1-x)B(T_M)],\quad
 B(t)=\frac{f(T_b)-u(T_h)}{T_b}-\frac{f(t)-u(T_h)}t.
$$
This preserves the historical infinite dilution chemical potential of each solute at the solvent's own melting point because $P$ vanishes linearly and the bracket cancels the thermal perturbation there. A variant replaces the outer $x$ and $1-x$ by the site fractions. The squared imbalance is symmetric in neighborhood labels, largest at dilution and zero at equal weighted availability. Dividing a monovalent local field among $z$ neighbors suggests $1/z$. The RMS of $z$ uncorrelated increments each of size $1/z$ scales as $1/\sqrt z$. Coordination counts and those two inverse measures are different hypotheses.

## 3. Feasibility before choosing coefficients

At a given concentration and pure baseline a weighted straight-line drop slope is a linear functional $L$ of the enthalpy vector. Since $L(1)=0$ and $L(T)=1$, the predicted total slope is $p+n d$ with $d=P L(u_s)$. The old local heat curve also measures an affine function with $d=P c_s$ at the sampled temperatures. For positive $d$ the admissible amplitudes at width $w$ are $[(y-w-p)/d,(y+w-p)/d]$. Intersect these intervals without selecting a value. A negative intersection length proves conditional incompatibility even for a freely chosen amplitude. A nonempty interval is only necessary when extra conditions are imposed. This calculation uses each of the two pure reference cases as an alternative requirement, with the same parameters. They are not independent observations. OR measurements are a smooth regression with an approximate width. The 382 sampled temperatures share provenance and never count as 382 experimental replicates.
## 4. Continuous bounds for the selected binaries

[enclose.py](enclose.py) covers **only** the 78 listed SP/carry candidates in [enclosures.csv](results/enclosures.csv), $0<x<1$ and 700 to 1360 K. The bounds account for continuous variation inside boxes. Polynomial and transcendental evaluations use double precision with numerical margins, not directed machine rounding. Independent tests check the endpoint and derivative calculations.

1. $P$ has a single maximum. For Rb this follows from the derivative of a cubic, and for Cs $P''$ is positive at zero, then negative through one after its one internal zero. The endpoints have $P'(0)>0>P'(1)$. Both $P$ are positive in the interior. Thus $H^E$ always has a single extremum unless identically zero. It changes sign at most once at fixed $x$, since $H_m'=n c_s>0$. The pure liquid heats and the excess heat are positive. These properties are model restrictions. They are not axioms for all real mixing enthalpies.
2. $F'=-H_m/T^2$ makes both endpoints and any zero of $H_m$ sufficient to bound $F$. Write $(b+q)''=A/B$, $B>0$. In the Rb formula the only denominator needed is $V^4$. For a Cs term use
$$
 \left[V L_r(ax/V)\right]''=-\frac{(ab)^2(1-r)^2}{V[ax+rb(1-x)]^2}.
$$
The normalized total curvature is
$$
 K=\frac{x(1-x)}{RT}G_{xx}
 =\frac{B+x(1-x)[A+BP''F]/R}{B}.
$$
It is affine in $F$ for each composition. Bound at both extreme values of $F$ padded by $10^{-7}$ J/mol/K. Expand numerator and denominator in Bernstein bases of equal degree on 200 composition intervals. If the denominator coefficients are positive, the ratio is a convex combination of the coefficient ratios. Their minimum bounds all states in an interval. Taking both extremes avoids an assumption on the sign of $P''$. A strictly positive minimum excludes any liquid–liquid split for these equations.
3. For a solid at light fraction $a$, define its drive $D_a=G+(a-x)G_x-G_a^s$ using full liquid quantities. Positive $D_a$ favors that solid. Then $D_{a,x}=(a-x)G_{xx}$ and
$$
 \partial_T(D_a/T)=-L_a/T^2,\qquad L_a=L_a^0+[P+(a-x)P']H_m.
$$
Here $L_a^0$ is the pure liquid combination minus solid enthalpy. It is constant for the carried compound in SP. For terminal standards use an absolute derivative bound from the three nonconstant terms of the fusion enthalpy. On each 10 K by .005 slab, enclose $P+(a-x)P'$ by Bernstein coefficients and $H_m$ by its endpoint values. Denote the lower bound for $L_a$ by $l$ after subtracting .01 J/mol.
4. With temperature limits $t_0,t_1$, $D_a(x,t_0)$ attains its maximum at the projection of $a$ onto the composition box by step 2. A uniform upper bound on $D_a/T$ on the slab is that maximum divided by $t_0$, plus $\max(0,-l)(1/t_0-1/t_1)$ and a $10^{-7}$ J/mol/K guard. A strictly negative upper bound excludes a root. Everywhere else $l>0$ is verified, so every root crosses downward. Each drive is continuous and has at most one zero at fixed $x$. At 700 K the maximum of the componentwise minima from the two sides of each composition box is positive. This bounds the envelope below because each drive is unimodal. At 1360 K even each solid's own maximum is negative. Thus the upper envelope has exactly one crossing at every $x$. At a smooth liquidus root $T'(x)=T(a-x)G_{xx}/L_a$. Branches rise toward their own solid composition. Changes of the active phase can make genuine corners. Absence of extra temperature roots does not require all the buried drives to have positive enthalpies everywhere.
5. Junctions are independently computed from two zero drives, checking the third. At the equimolar liquid–compound equality inspect the terminal drives. A positive Li drive hides that putative maximum, consistent with a peritectic. With two negative drives it is exposed and the neighboring contacts are eutectic if both terminate outside the center. Where the result changes under a credible change of standard, we report the ambiguity.
## 5. Joining the edges and taking derivatives

Use component labels L, N, K, R, C for LiF, NaF, KF, RbF and CsF. The four-component calculation uses L,N,K,C in this order. The reduced amount basis avoids an independent anion fraction. For the evaluated Gibbs energy $g$, take all temperature derivatives at fixed composition, and let $u$ be any composition increment with $\sum u_i=0$. Then
$$
 \bar g_i=g+g_i'-x\cdot\nabla g,\quad
 d_x\bar g_i=(e_i-x)^T g''u,\quad
 \sum_i x_i d_x\bar g_i=0.
$$
Euler's identity and Gibbs–Duhem hold for each smooth term. Linear combinations and differentiation with respect to temperature give the corresponding partial enthalpies and heat capacities. All excess quantities are relative to the same liquid standards. The reference heat capacities are constants for SP. The equation for liquid minus solid then implies a crystal heat capacity. It need not coincide with a separately tabulated crystal heat. Do not combine the two without recalculating the cycle.

Let $s=x_i+x_j$ and $r=x_i/s$. The Kohler continuation of a binary $g_{ij}^E$ is $s^2 g_{ij}^E(r)$. In the code it is evaluated as $x_i x_j g_{ij}^E(r)/[r(1-r)]$. The extension vanishes with its gradient at $s=0$ and is smooth on the open simplex. The Hessian need not have a unique limit at the absent pair. The alternatives in [assembly.py](assembly.py) use a ratio of two linear forms in place of $r$, keeping the same prefactor $x_i x_j$. The five-point differences act only on the smooth binary coefficient. The rest of the chain rule is analytic. In the final family each lower-dimensional restriction uses exactly the same liquid surface. Competing solid branches are determined by the active species.

For the ten-coefficient central liquid write $l,n,k,c$ for the four fractions, $D=\sum_i w_i x_i$, $w_i=\sqrt{r_i}$ for proxy distances $(1.96,2.31,2.69,3.04)$ Å. With $B$ the entire Li–Cs result of section 1 and $\rho=2(w_L+w_K)lk/D$,
$$
 g^E=\rho A + (l+c)^2 B(l/(l+c),T)
 -7381ln + 2.355 T n(l+k)+2171c(n+k)
 +20RT\lambda lnk^3 + g_{\rm ind}.
$$
Here $ln$ denotes $l$ times $n$ and $\lambda=-0.25759695136318056$. The three weak coefficients, the three coefficients of $H_{0,C}=-x(1-x)[11050+7450x+5525x(1-x)]$, the multinomial coefficient and $(U,h,J)$ use ten degrees of adjustment. The constraint is on adjustable liquid coefficients per system. Pure and solid assessments, fixed oscillator pairs, anchor conventions, geometrical choices, the archived count histograms, point-field prefactor and electronic descriptors carry additional information. Making one of them adjustable would require a recount. Screening forms retrospectively entails selection even when no real-valued parameter has been estimated.

$A$ is the ordered Li–K energy, $U+f$ from the axial model with $h$ replaced by $hr$. Use the [earlier occupancy calculation](../consistency_limits/proof.md), sections 1–3, with $(a,k')=(w_L l,w_K k)/D$ and combined background $b=1-a-k'$. For count $m=6,\ldots,13$,
$$
 B_m(z)=mz(1-z)^{m-1},\qquad
 P_m=3-2[B_m(a)+B_m(k')]+m(m-1)ak'b^{m-2}.
$$
Count weighting gives $r=E(P_m)/E(P_{*,m})$ where the star is the equal-amount binary. The expectations use the published count inputs and the inherited temperature-dependent tilt, including each temperature derivative. Subtract $(T/T_a)[f(T_a,hr_a)-f(T_a,h)]$ from $A$ with $T_a=764.976822$ K. This fixes one full isotherm on this geometry. It changes the entropy and leaves the ordering enthalpy at a given composition unchanged relative to the unanchored response. The Cs kernel shares $h,J$ with Li–K and uses $r=1$. The two inherited band pairs enter as differences. The central $U,h,J$ are −3669.813857 J/mol, 57.822076 and 1097.872136 K. [path28.py](path28.py) implements these formulas.

For two opposing independent draws of a scalar field proxy $F_i=Z_i^*/r_i^2$ the mean squared difference is $2\sum_{i<j}x_i x_j(F_i-F_j)^2$. Multiplying by $-\alpha/2$ gives the induced energy in electrostatic units. The first test in [fields28.py](fields28.py) uses $\alpha=\sum x_i\alpha_i$ and removes the binary projection of this average on each pair, since the binary model already contains polarization implicitly. An alternative assumes an isolated center $d$, larger than both sources, with the remaining $m-2$ independent sites free of $d$. One active direction gives
$$
 g_{\rm ind}=-K_e\sum_{i<j<d}\alpha_d x_d x_i x_j(F_i-F_j)^2(1-x_d)^{m-2},
 \qquad K_e=1.389354576\,10^6\ {\rm J\,Å/mol}.
$$
Here $m=6$ and the optical $\alpha_d$ in Å³ is the cubic-crystal polarizability per salt minus the LiF value. Incorporating the reverse ordering of the two sources cancels the one-half. Using two or three independent directions multiplies this result by two or three. Field correlations, finite cation size and the distinction between pure-crystal and molten-state response are omitted. These are alternative closures and are never added to one another. At fixed composition the term is purely enthalpic. In particular it cannot repair a heat-capacity discrepancy.

## 6. Bounds on the complete four-component liquid

These estimates are for the main SP, common, bath, trace, six-site optical model. The temperature interval is 550–1360 K. A bound on total liquid heat applies also to the 441 inherited thermal scenarios. The curvature calculation uses only the central parameters. It concerns the liquid, including its mathematical metastable continuation. It does not certify the number of solid phases in nature.

**Heat.** Recompute the interval bounds of the [earlier field analysis](../consistency_limits/proof.md) with 512 temperature cells and the new weights. The categorical count law is unchanged by combining Na and Cs labels into the unblocked background. Section 3 there applies with $P_m$ range at most $4(5/6)^5$ and normalization at least 2.613. With dots denoting logarithmic T derivatives, [floor28.py](floor28.py) gives $|\dot r|<1.246$, $|\ddot r|<7.420$. The nonnegative susceptibility square may be discarded. Each negative oscillator heat is bounded as in section 1 at 550 K. Their total magnitude in units of R per mode is at most 0.01712. With $S=2(1/w_L+1/w_K)$, $W=\max w_i$, $\rho\le WS/4$, $WS<4.617$, and $n_C P_C<3.31(1.24)$, a conservative lower bound is
$$
 C_p>64-R\{0.01712(WS/4+3.31\cdot1.24)
             +(WS/4)h_{\rm upper}(1.246+7.420)/550\}.
$$
The [actual arithmetic](results/positive.csv) uses unrounded bounds with $h_{\rm upper}=58$ and 105 K. The results are 54.48 and 47.37 J/mol/K rounded down.

**Coordination correction.** A unit direction has $\sum u_i^2/x_i=1$ and $\sum u_i=0$. Put $\pi_i=w_i x_i/D$. Then $D\sum (d\pi_i)^2/\pi_i\le W$. Combining Na and Cs into one variable can only reduce this last norm, by Cauchy–Schwarz. Thus all the earlier inequalities for a perspective on the weighted triangle remain applicable to the correction alone. Recompute the two directional bounds with zero allocation to the base energy, using $58/550$ and $58/764$ for the maximum field prefactors. The bound on susceptibility uses $J/T>0.72$. The two losses relative to ideal are strictly below .227 and .146 for every count, with the [directed interval calculation](results/path_loss.csv) at 30 decimal digits. This step does not presume statistical independence between the two blocking events.

**Remaining Hessian.** For $r=1$ the same thermal function enters the two strongly interacting pairs. In units of $RT$ every temperature-dependent coefficient is affine in $1/T$ and
$A_0=(U+f(T,h))/(RT)$. The two integration constants in the Cs energy do not spoil this identity. Since $dA_0/d(1/T)=H_A/R$ and $dH_A/dT=C_A>0$, $A_0$ is strictly concave in $1/T$. To verify the heat sign on this longer interval, $0.208<y<2.035$ by the endpoint solutions of the fixed-field equation. Thus $(y/\cosh y)^2>0.04$ everywhere by unimodality, exceeding the negative band bound. The largest gap of $A_0$ above the chord is where $H_A/R$ equals the chord slope. [continuum.py](continuum.py) finds 862.296 K, gap 0.076778 rounded up. Enclose the curve by the chord and its shift by .077. At each of the four vertices only the static composition Hessian need be checked. The Li–Cs column is $F/R$ in section 1, excluding its separate entropy term. The parallelogram shifts it by $n_C$ times the chord shift.

[continuum.cpp](continuum.cpp) covers the unit cube $(r,s,q)$ with $x=(sr,(1-s)(1-q),(1-s)q,s(1-r))$. Every state is covered, including limits at $s=0,1$. Use these directional derivatives for any tangent $u$, denoting first variations by $\delta$.
$$
\begin{split}
 \delta^2[s^2 B(r)]&=2 B(\delta s)^2+2 B'(\delta l-r\delta s)\delta s
                     +B''(\delta l-r\delta s)^2,\\
 \delta^2[lk/D]&=2(\delta l-l\delta D/D)(\delta k-k\delta D/D)/D.
\end{split}
$$
The thermal and entropy ratios are handled by linear interpolation of their positive denominators. All polynomial terms are differentiated directly. To the dimensionless excess Hessian add $0.5499\,{\rm diag}(1/x_i^{\rm upper})$, padding each upper fraction by $10^{-12}$. Bound each diagonal below. For each of the eight sign patterns of a direction up to reversal, take the lower off-diagonal limit when $u_i u_j\ge0$ and the upper when it is negative. Each resulting symmetric matrix gives a lower bound on its orthant. Project onto $e_i-e_4$ for $i=1,2,3$ and require positive elimination pivots on the whole tangent subspace for all eight matrices. Subdivide uncertain boxes. All four vertices pass in 155,687 terminal cells in total. This leaves at least $1-.55-.227-.146=.077$ of ideal curvature for the complete central model. Positive definiteness in the open simplex and in each face excludes an internal liquid miscibility gap.

This last cover uses padded binary64 calculations with coefficient padding $10^{-10}$, Hessian padding $10^{-7}$ and elimination margin $10^{-6}$. As in section 4 this is a numerical enclosure, without a machine-checked roundoff proof. The independent [numerical Hessian comparisons](results/simplex_cross.csv) test 192 interior compositions at eight temperatures. They are implementation checks, not a substitute for the cover. No analogous continuous claim is made for off-center scenarios, other closures or the liquidus root count in four dimensions.
## 7. Phase references, drives and amounts

Let $F_i=g_i^l-g_i^s$ and $f_{LM}=g^s_{LM}-(g_L^s+g_M^s)/2$ per salt component. With $\nu_i=F_i+RT\ln x_i+\bar g^E_i$, a pure crystal has drive $\nu_i$ and the line compound has drive $(\nu_L+\nu_M)/2-f_{LM}$. The compound database function in [phase_reference.py](phase_reference.py) is $(F_L+F_M)/2-f_{LM}$. In the carry convention subtract $T[G^E_{\rm new}(1/2,T_b)-G^E_{\rm old}(1/2,T_b)]/T_b$ from this function. At that state the new liquid and compound shifts cancel in the drive. The preserved values are about +88 and −1 J/mol for Rb and Cs respectively. The D convention directly imports the pure-liquid-to-compound function and D_match preserves the old drive at $T_b$ while using D enthalpy. Importing an assessment out of context is a sensitivity calculation. A common linear change to the energy zero in every phase cancels exactly.

The crystal scenario uses $E_{\rm static}+\Delta F_{\rm vib}$ per component. For each oscillator $\theta=h\nu/k_B$, $F=R[\theta/2+T\ln(1-e^{-\theta/T})]$. Normalize to six vibrations per neutral component and subtract half the sum of the pure salts. The zero-point part is included. The same normalization applies to the double salt since its formula has twice as many atoms. [solid.py](solid.py) interpolates mode sums at 10 K knots by matching values and two derivatives. Its keepH alignment adds a term linear through the origin to the formation energy. The additive entropy restores the historical liquid–compound drive without changing the archive enthalpy. The static and harmonic terms, uncertainties in mixing functionals, treatment of unstable modes and uncertainty in the reference slope are distinct.

For a binary solid with solute fraction $y$, maximize $y\nu_i+(1-y)\nu_j-g_{\rm mix}^s(y)$ on the allowed branches. An ideal solution with added linear cost $cy$ gives
$y={\rm logistic}[(\nu_i-\nu_j-c)/(RT)]$. The constant is 18895 J/mol for LiF in NaF and 24770 J/mol for NaF in KF. A regular solution adds $\Omega y(1-y)$ instead, with positive curvature for $\Omega<2RT$. For the asymmetric KF–CsF substitution use $y=y_K$ and $H_s=y(1-y)(11300+50000 y^2)$. On $[0,.45]$ and $[.99,1]$, the minimum of $RT+y(1-y)H_s''$ is positive even at 550 K by the derivative roots of the quartic. The intervening interval lies above the line between .28 and .997 at 1400 K with at least 35 J/mol to spare after a first derivative bound. Decreasing temperature increases that gap since the entropy cost $y\ln y+(1-y)\ln(1-y)$ is convex. Thus only the two stated branches can maximize the drive on this temperature range. [old_edges.py](old_edges.py) and [solid_intervals.csv](results/solid_intervals.csv) supply the bounds. The primary model treats K with Na and K with Cs as separate solid branches. A simultaneous substitution test allows Na on up to half the K-type sites.

On heating at a fixed composition, the last solid disappears when the maximum drive passes downward through zero. The code brackets and bisects that crossing, with scans for competing roots. For a tie between $d$ solids in $d$ components solve their simultaneous equalities using $d-1$ log ratios and temperature. Test all omitted drives. If columns of $A$ are the active solid compositions and $x_*$ is the contacting liquid, $A^{-1}x_*$ gives the reacting amounts in mole units. Positive coefficients define a eutectic, a negative one implies a reactant on the opposite side. For bulk $b$, nonnegative $A^{-1}b$ is necessary to reach the tie from all solids. The fraction that melts at that tie is
$$
 \min_{i:(A^{-1}x_*)_i>0}\frac{(A^{-1}b)_i}{(A^{-1}x_*)_i}.
$$
Only apply this rule after checking the active phases. For subsequent melting [portion28.py](portion28.py) solves mass balances and zero drives for subsets of L, NL and KN, using the composition derivative of each solid solution and the tangent liquid Hessian. It checks positivity and omitted drives at every saved state. Mass fractions are $n_l M(x_l)/M(b)$. A DSC endset or loss of diffraction may depend on an instrument's sensitivity to the remaining phase. No detection threshold is inferred from equilibrium.

## 8. Two necessary conditions for Rb ternaries

In LKR suppose that the eutectic decomposes into LiF, LiRbF₂ and a single K–Rb solid solution at potassium fraction $y$. Then $\nu_L=0$ and $\nu_R=2 f_{LR}$. At any admissible contact
$$
 RT\ln(1-y)+\Omega y^2=2 f_{LR},\qquad
 x_K\le (1-x_L)y.
$$
The second inequality follows by putting every non-Li site into the regular solid, which maximizes its amount. At $X=(.400,.325,.275)$ it requires $y\ge .325/.6$. At $\Omega=2500$ J/mol the left side is strictly decreasing, so the midpoint at 713.15 K requires $f_{LR}\le-1946$ J/mol. Even allowing any regular solid with $\Omega\le2RT$, replace $\Omega$ by $2RT$ and use the lowest temperature, 703.15 K, to get the least restrictive $-565$ J/mol. No liquid term can change either inequality when the solids are fixed.

For [the 60 tests](results/solid_bound.csv), $f'=(f-H)/T$ is negative. The sign is checked with a heat bound on the analytic functions or Bernstein derivative bounds on the interpolant. With $\Omega$ fixed, using the most negative $f$ and lowest $T$ gives an upper bound on $y$. Differentiating the equality divided by T gives $y'>0$ if $2H>\Omega y^2$, allowing a tighter endpoint bound. For the measured binary near equimolar K–Rb, the two liquid potentials have opposite composition slopes. At the lower checking temperature take their separate maxima at opposite ends of the reading interval. The maximum drive of any solid with $\Omega\ge5500$ is bounded above by using 5500 and these optimistic potentials. It is negative even 15 K below the lower marker limit. For larger T up to 1360 K the scaled drive for every fixed $y$ decreases, as the pure fusion enthalpies both exceed 19 kJ/mol, the liquid partial excess enthalpies are nonnegative and the comparison solution removes at most 1375 J/mol. The historical homogeneous binary liquid and the phase assignment enter this additional check.

If an ideal K substitution $q$ on the non-Li sublattice of the compound is allowed, then $\nu_R=2f_{LR}+RT\ln(1-q)$. This gives $q=1-\exp[(\nu_R-2f_{LR})/(RT)]$. The number of substituted non-Li sites per mole of feed is $[y(1-x_L)-x_K]/(y-q)$. [Substitution requirements](results/substitute.csv) are illustrative necessary conditions. They are not estimates of the real occupancy or a fitted metastable end member.

For either LKR or NKR consider only a terminal pure crystal and the K–Rb solution with $y=x_K/(1-x_1)$. The solid combination is feasible. Liquid stability at X at temperature T requires
$$
 g^E(X)\le X\cdot(\nu^s-F)-RT\sum X_i\ln X_i.
$$
If the contact is an actual stationary minimum on that two-solid line, chemical potentials must also equal those of the solid plane. The required partial changes follow directly. A correction $A x_1x_2x_3$ changes partial $i$ by $A x_1 x_2 x_3(1/x_i-2)$ so it cannot give mixed signs at the LKR point. If all directional curvatures are bounded above by $M$ times ideal along $X\to q$, integration of the second derivative with the positive Taylor remainder kernel gives
$$
 g(q)-g(X)-\nabla g(X)\cdot(q-X)
 \le MRT\sum_i q_i\ln(q_i/X_i).
$$
At the assumed tangent the left side is the liquid energy at $q$ minus its solid plane. On the binary edge $q=(.2,0,.8)$ this requires $M\ge4.63$ for NKR with SP and the stated edge. The argument is conditional on the tangent, while the earlier stability inequality needs only an admissible solid mixture.

## 9. Four-solid plane and sodium insertion

Suppose an all-solid feed in LNKC is supported by L, NL, KN and LC, and all four amounts are strictly positive. Relative to pure solids the unique plane has
$$
 \mu=(0,RT\ln(1-u),RT\ln(1-v),2f_{LC}),\quad
 u=e^{-18895/(RT)},\quad v=(1-u)e^{-24770/(RT)}.
$$
This follows by applying the Henry-solution equalities of section 7 successively. For every possible liquid $Y$ define
$$
 d(Y,t)=Y\cdot(F-\mu)+Rt\sum_i Y_i\ln Y_i+g^E(Y,t).
$$
If any $d<0$, an infinitesimal amount of that liquid can lower the total energy at fixed bulk composition, because the four starting amounts admit a small change of either sign. Thus $d\ge0$ everywhere is necessary below or at first melting. One counterexample suffices. The four feeds lie inside the simplex of the solids and omitted crystals are above the plane for [the screened cases](results/onset_plane.csv). A negative value at $X=(.455,0,.300,.245)$ survives every purely four-component term that vanishes on that face.

Now deliberately grant an exact ternary tie at $t_3=661.2$ K at X with L, LC and a K-rich solution in equilibrium. Assume the plane at $t_3$ includes the same stoichiometric L and LC. Continue that ternary plane with the K-rich branch. Its K potential cannot exceed zero if pure K is an alternative. The bound requires this condition throughout the interval. Assume that the effective enthalpy of the liquid relative to that continuing ternary plane, at fixed X, lies between zero and $H_{\max}$. Integrating Gibbs–Helmholtz gives
$$
 d(X,t)\le\delta=-X_K\mu_K(t)+H_{\max}\max(0,1-t/t_3).
$$
This bound is conditional on these assumptions. The upper enthalpy used is a stress scale, not a measured confidence limit. Let $Y=(1-z)X+z e_N$ and $a=F_N-\mu_N$. Write $C(z)=z\ln z+(1-z)\ln(1-z)$, $I=[g^E(Y)-(1-z)g^E(X)]/z$. Then
$$
 d(Y)=(1-z)d(X)+z(a+I)+Rt C(z),\qquad
 I\ge [-Rt C(z)-(1-z)\delta]/z-a.
$$
The largest right side is $-Rt\ln z_*-a$ at $z_*=1-\exp[-\delta/(Rt)]$. This follows by differentiation. It constrains the finite increment at that particular fraction, even if the unknown correction varies with $z$. Inverting at a fixed witness instead yields a necessary $t_3$ or $H_{\max}$ for the unchanged increment. [plane28.py](plane28.py) and [portion28.py](portion28.py) record both tests.

There is also an exact curvature test independent of the chosen increment model. If $z(1-z)d''(z)/(Rt)\ge m$ along this path, $d-mRt C$ is convex. Its graph lies below its chord, so
$$
 0\le d(z)\le (1-z)\delta+za+mRt C(z).
$$
The minimum of the right side is $-mRt\ln[\exp(-\delta/mRt)+\exp(-a/mRt)]$. The positive solution $m_*$ of the sum of exponentials equal to one is an upper bound on the smallest normalized curvature along this path. At $z_c=\exp(-a/m_*Rt)$ define the measured-by-model secant ratio $m_{\rm sec}=1-z_c I/[-Rt C(z_c)]$. It is the actual chord deficit in units of the ideal chord deficit and must be $\le m_*$. This condition is stronger than observing that a sampled minimum happens to be below the cap. At 659.15 K with $H_{\max}=25$ kJ/mol, $m_*=.67649$, $z_c=.02528$, $m_{\rm sec}=.95219$ for the central law. The common endpoints give a violation of 178 J/mol at that composition even with the granted ternary tie. See [window28.py](window28.py).

## 10. The vapor condition and an opposing shape constraint

At 900 K in the two-species ideal gas convention the pure-liquid standard gives $p_j^*=10^5\exp[(j g_C^l-g_{j}^{gas})/(RT)]$ Pa, $j=1,2$. At liquid activity $A$, the Cs-equivalent signal is $p_1^* A+2p_2^* A^2$. Summing molecules instead uses a multiplier of 1, and the monomer-only convention uses 0. The gas standard is anchored independently of SP liquid–solid differences. The standard-state transformation would have to be applied consistently if pure-liquid and gas functions were jointly changed. None of the pressure tests establishes the absence of other vapor species.

Let $d(z)$ now denote the gap on the line from FLiNaK to CsF, and $U=.043$. Define the intercepts $a=d(U)-U d'(U)$ and $b=d(U)+(1-U)d'(U)$. Convexity from the host to U gives $a\le d(0)$. The second intercept is the chemical potential of CsF relative to the solid plane. Integrating Gibbs–Helmholtz at fixed U from $T=900$ K gives
$$
 b=F_C(t)-\mu_C(t)+Rt\ln U+(t/T)\bar g^E_C(T)+(1-t/T)\langle\bar H_C^E\rangle,
$$
where the average weights temperature by $1/T'^2$. Only the fourth term is inferred from the pressure. The enthalpy average in this test comes from the model. It cannot be inferred from one pressure.

If $z(1-z)d''/(Rt)\le M$ from U to 1, then $d-MRt C$ is concave there. Its tangent at U bounds it above. With $a_0=d(0)$ or a known tighter upper bound on $a$,
$$
 d(z)\le(1-z)a_0+zb+MRt\left[z\ln(z/U)+(1-z)\ln((1-z)/(1-U))\right].
$$
When $b<0$ and $a_0\ge0$ the minimizer is to the right of U. Nonnegativity therefore requires
$$
 b\ge -MRt\ln\!\left[\frac{1-(1-U)e^{-a_0/(MRt)}}{U}\right].
$$
A negative upper estimate at U already rules out all finite $M$. For the central case $a_0=1796$ J/mol at 659.15 K. Retaining the model's weighted enthalpy and host gap but imposing the pressure band gives $M\ge2.447$ even at the favorable end. Combined with the preceding section this requires a directional curvature ratio of at least $2.447/.67649=3.617$ between the two paths. A different choice of reference, endpoints, enthalpy or transition identity changes this number. It is not a universal curvature requirement. The actual tangent with model values gives an even stronger necessary limit for the model itself. Direct negative gap witnesses are decisive even when a finite grid cannot upper-bound a continuous maximum.
## 11. Reversible melting and two heat references

All amounts below are in moles of salt formula units, counting the double salt as two. For feed $y$, liquid $x$, solid compositions $s_j$, and amounts $b_l,b_j$, require $b_l x+\sum b_j s_j=y$ and all amounts nonnegative. Let $D_j$ be the solid drive and $L_j$ the analogous liquid-to-solid enthalpy difference at the equilibrium compositions. The model uses pure liquids as zeros at the temperature in question. Then
$$
  G=\bar g_l\cdot y-\sum_j b_j D_j,\qquad
  H=\bar h_l\cdot y-\sum_j b_j L_j .
$$
The initial jump in J/g is the first liquid amount times the molar reaction enthalpy divided by the feed molar mass. Above it the enthalpy is also evaluated independently from the liquid bulk enthalpy plus the solid solution costs and pure fusion corrections. Differences between calculations must be below .001 J/mol. The liquid heat capacity of the pure constituents is added back to the secants of the reduced enthalpy to obtain the full reversible heat response of the mixture.

[Melting tables](results/melt_curve.csv) use equilibrium minus the all-solid continuation to define early heat, and the all-liquid continuation minus equilibrium for remaining heat, all at the same $T$. The symbols NL and KN refer to substitution, see section 7. The first point is $10^{-4}$ K above the tie. The integrated quantity in [melt_heat](results/melt_heat.csv) includes the jump and change of reduced enthalpy through $10^{-4}$ K below the final liquidus. Its baseline subtracts pure liquid sensible heating over the melting interval. It is distinct from a calorimeter's baseline and from an integral on an arbitrary heat-flow axis. A finite interval maximum and the initial jump are distinct. None of the peak heights estimates an instrumental sensitivity.

## 12. Electronic nonideality beyond fitted edges

Use a fluoride and six cations along the positive and negative Cartesian axes, lengths $r_i$ in section 5. The [spectral inputs](results/shell_spectrum.csv) use atomic units except distances marked Å. The four calculated fluoride polarizabilities correspond to four pure melts. Our environment rule uses their arithmetic average for the six neighbors, one sixth per neighbor. The fixed-anion control uses 7.9. A separate free-ion control changes both anion and cations. For a one-pole response $\alpha(iu)=\alpha(0)/(1+u^2/\omega^2)$ the homonuclear London integral gives $C_6=(3/\pi)\int_0^\infty\alpha(iu)^2du=3\alpha(0)^2\omega/4$. Transfer the free-ion frequencies and replace the static polarizabilities. This assumes the response changes by its oscillator strength. No optical gap in a melt was measured here.

Let $r_{ij}$ be a separation and $\hat n$ its unit direction. Construct a real symmetric 21 by 21 matrix $K$ with identity diagonal blocks and
$$
 K_{ij}=\sqrt{\alpha_i\alpha_j}\,(I-3\hat n\hat n^t)\,h_{ij}/r_{ij}^3,\quad
 h_{ij}=1\ \text{or}\ \sqrt{1-\exp(-u)\sum_{a=0}^6 u^a/a!},\qquad u=1.9r_{ij}.
$$
For diagonal $W$ repeating each $\omega_i$ three times, the correlated zero-point energy and the static relaxation are
$$
 E_0=\tfrac12\mathrm{Tr}[\sqrt{WKW}-W],\qquad E_s=-\tfrac12 v^t K^{-1}v,\quad
 v_i=\sqrt{\alpha_i}\,\mathcal E_i.
$$
Positivity is checked configuration by configuration. The lowest modes are high compared with $k_BT$ on the domain, so only the ground state is kept. Displacing a quadratic potential does not change its level spacings. For fluoride-only relaxation take $K=I$ and drive only the fluoride. For the coupled response retain $K$ and drive only the fluoride. The open test drives all sites by the point charges of the shell. With no embedding it leaves uncompensated charge and artificial outer fields. These cases are adverse controls. None represent a cluster in chemical equilibrium with the melt.

The bare field sums $q_j\hat n_{ji}/r_{ij}^2$. The soft field multiplies unlike pairs by $1-c\exp(-br)\sum_{a=0}^4 (br)^a/a!$ with the larger positive strength on the fluoride. The missing Li response coefficient is taken zero. This and the square-root mapping of the dispersion damping onto a coupling are explicit modeling choices. For the independent pair comparison use
$$
 E_2=-\sum_{i<j}\frac{3\alpha_i\alpha_j\omega_i\omega_j h_{ij}^2}
 {2(\omega_i+\omega_j)r_{ij}^6}.
$$
The conventions for the $c$ columns follow the nonzero F–Li row when only fluoride responds in the original parameterization. The combinations with finite Li polarizability are sensitivity cases.

For each energy $E$ sum over all $4^6$ configurations, with probability $\prod_i x_i^{n_i}$ per assignment. Grouping equivalent **counts** requires averaging geometries within the group. The energy of static configurations is averaged as a first-order free-energy perturbation on independent sites. A temperature-dependent distribution or higher cumulants would change this approximation. Use one shell per fluoride. Subtract the linear pure continuation, calling the result $B(x)$. Only
$$
 Q(x)= B(x)-\sum_{i<j}(x_i+x_j)^2 B((x_i e_i+x_j e_j)/(x_i+x_j))
$$
enters the liquid, with zero contribution from an absent pair. The power-six average and its first two derivatives are analytic. Section 6 gives the pair Hessian. Dispersion-only variants add $Q_0$ to the reference. Other static tests replace the optical term by $Q_s$, optionally adding $Q_0$. Energies are independent of temperature, hence $H_Q=Q$ and $C_{p,Q}=0$ at fixed composition. Every binary is unchanged.

**Cancellation.** Any average of one-site terms and two-site terms has degree at most two in the fractions. Once the vertices vanish, such a polynomial on the simplex is a sum of $c_{ij}x_ix_j$ and the binary projection removes it exactly. The London term has this form even with an affine fluoride polarizability, because each fluoride–cation pair depends linearly on the average fluoride response and the identity of that cation. A fixed fluoride driven by opposing independent contacts also has this form. The nonzero effect can come from variation of the response with the shell times a squared field, or from higher orders of mutual induction or electronic correlation. This is why the size of the whole dispersion energy is a poor estimate of the correction available to a model already calibrated on binaries.

## 13. A simultaneous test that excludes any fixed convex combination

The new [witness](results/witness.csv) uses $Y=0.94 X+0.06e_N$, with $X$ from section 9. This test does **not** assume the experimental ternary tie, any value of $H_{\max}$, or a curvature limit. Keep the four solids and common SP standards. Use $D=d(Y,t)$ and $M=\bar g_C^E(\mathrm{feed}(.043),900)$. With $M_+$ inferred from the upper pressure .538 Pa a successful joint assignment needs $D\ge 0$ and $M\le M_+$. Therefore for any positive $a$ it needs
$$
 B_a=D-a(M-M_+)\ \ge 0.
$$
All quantities on the right except the constant are linear in the whole Gibbs function and its composition derivatives. Under composition- and temperature-independent convex mixing a linear functional cannot exceed its maximum on the listed generators. This also covers separate convex mixing of the paired thermal scenarios. No weights or parameters have been optimized. The feed is inside the four-solid hull, including the actual INL composition as verified independently in the heat calculation. The same four-solid support and binary anchors are essential.

Use $a=.10$ for the reference, field-off and thirty shell tests. The [upper limits](results/inequality.csv) across all 32 times 441 cases are −572.88 and −736.45 J/mol at 651.75 and 659.15 K. Adding the twelve distinct remaining [direction tests](results/direction_scores.csv) weakens the result. At .10 the 12-site, three-direction and distributed, three-direction cases have positive values near 27 and 28 J/mol at the lower temperature. The [expanded test](results/inequality_expanded.csv) uses .08, giving −51.70 and −215.27 J/mol. The separator and test composition were chosen retrospectively. A single separating inequality suffices for exclusion. The slope is an analysis device and does not occur in any physical model. At $D\ge 0$, the pressure must be at least the value obtained from $M\ge M_+-\max B_a/a$. Check the other gas conventions separately. Small margins relative to uncertainties in the four-solid plane should be interpreted cautiously.

The conclusion does not extend to arbitrary composition- or temperature-dependent gates, alternative phases or arbitrary electron-transfer chemistry. A variable weight contributes its own first and second derivatives. Such generalizations must restore the binary limits, use an explicit thermodynamic potential, and pass the thermal and shape tests again.
## 14. Composition-dependent symbolic network

A pointwise bound survives where an affine test involving derivatives no longer applies. Remove the six open-shell cases from the 44 models. For every one of the 38 remaining laws across the 441 cases, the liquid gap at $Y$ at 659.15 K is below −143 J/mol. Even a varying convex combination of the **whole Gibbs functions** gives a negative value there, provided the weights are nonnegative and sum to one at that point. This uses neither vapor nor the assumed enthalpy ceiling. [The same argument](results/pointwise_expanded.csv) at 651.75 K is inconclusive over the thermal grid. These are one-sided tests. The result does not preclude additive or nested mechanisms outside the old range.

[Symbolic networks](symbolic28.py) work at the level of individual triplet channels. For $i<j<k$ in order of size, define $I$ as that summand of the isolated-field energy in section 5. Use the gate
$$
 w_m(x_k)=\Pr(\mathrm{Binomial}(4,x_k)\ge m)
$$
for $m=1,2,3,4$. This is a polynomial under independent draws. The alternative strain energy uses $\kappa_i=A_i b_i^2\exp(-b_i r_i)$, a local curvature of an exponential repulsion in atomic units. Sharing one common displacement $r$ costs $\frac12\sum_a \kappa_a(r-r_a)^2$. Minimize over the displacement first for the extreme pair $i,k$ and then for all three. The extra minimum cost is
$$
 E=\frac12\frac{\kappa_j(\kappa_i+\kappa_k)}{\kappa_i+\kappa_j+\kappa_k}
 \left[r_j-\frac{\kappa_i r_i+\kappa_k r_k}{\kappa_i+\kappa_k}\right]^2.
$$
Set $S=6x_i x_j x_k E\,d/3$ after converting to J/mol. The factors count the orders of the triplet and retain either $d=1$ projected direction or $d=3$ directions. The strain and induction heuristics have distinct geometry. The probability of additional contacts is conditioned on a fresh set of draws. Combining it with the isolation probability inside $I$ is a hierarchical assumption, not an assertion that the very same four contacts are simultaneously isolated and crowded. The projected wall cost ignores the attractive curvature, local rearrangement and strain accommodation. These alternatives test a scale and sign.

Three symbolic trees replace $I$ by $(1-w)I$, $I+wS$, or $(1-w)I+wS$. For each temperature-independent product $wD$ the composition Hessian is $wD''+D w''+w'D'^t+D'w'^t$. All first and second derivatives enter the calculation of the activities, phase boundaries and shape. Along a temperature-sensitive extension there would also be an extra heat $-T(2w_T D_T+w_{TT}D)$ beyond the weighted heats. This is a reason to use smooth branch probabilities instead of hard decision surfaces. The [full table](results/network.csv) retains failures and the [scenario table](results/network_grid.csv) includes only models with resolved light equilibrium. The probability threshold is discrete. No continuous coefficient was estimated.

One next symbolic operation would introduce normalized reference probabilities $\pi_s(x)$ for local structures with conditional costs $\epsilon_s$ and use $-RT\ln\sum_s \pi_s\exp[-\epsilon_s/(RT)]$. For temperature-independent probabilities and costs the heat at fixed composition is $\mathrm{Var}(\epsilon_s)/(RT^2)$. This gives a sign test before any implementation. A new positive fluctuation heat added on top of the current model cannot fix its overprediction of the Argonne series. It would need to replace an existing response or be evaluated relative to a consistent pure and binary baseline. A log sum of costs all below a required value also cannot exceed their maximum, so changing the averaging operation alone would not evade the pointwise test. This extension is a proposal, not a tested result.
