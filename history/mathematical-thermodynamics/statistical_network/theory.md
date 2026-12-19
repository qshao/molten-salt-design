# Statistical Gibbs networks and exclusion inequalities

All molar quantities count neutral salt components. LC is ½ LiCsF₂. L, N, K and C denote LiF, NaF, KF and CsF, in that order. Energies are in J/mol and temperatures in K. These are equilibrium models for a common-anion system, using pure liquids as activity standards. Molecular descriptions are hypotheses. The data do not directly measure the node populations.

## 1. Frozen background and parameter count

Set $x=(l,n,k,c)$, $w_i=\sqrt{r_i}$ with distances 1.96, 2.31, 2.69 and 3.04 Å. The new term replaces the induction channel of [the previous generator](../entropy_transfer/proof.md). The exact background is the response-off bath model with common geometry and the trace rule in [path28](../entropy_transfer/path28.py) and [assembly](../entropy_transfer/assembly.py).

$$
g^E_0=\frac{2(w_L+w_K)lk}{x\cdot w} A(x,T)
 +(l+c)^2 B(l/(l+c),T)-7381ln+2.355Tn(l+k)
 +2171c(n+k)+20RT\lambda lnk^3 .
$$

Here $ln$ denotes $l$ times $n$. The absent pair contributes zero. $A$ contains the shared orientational response and two fixed band differences, $B$ the Li–Cs binary including its entropy reference. See the [parent report](../entropy_transfer/report.pdf), pp. 2–3 and its derivative audit for the shared orientational partition. The parameter count is three shared ordering coefficients $U,h,J$ (about −3669.81 J/mol, 57.822 and 1097.872 K), three Li–Cs enthalpy coefficients (−11050, −7450, −5525), three weaker interaction coefficients displayed above, and one entropy coefficient $\lambda\simeq-0.257597$. The descriptors and gas and solid functions are frozen inputs, with information content of their own. The 441 scenarios replace the same three ordering coefficients with archived values, keeping the same count. Shape selection is retrospective. None of the new models used parameter optimization.

## 2. Statistical nodes

For $i<j<k$ multiply a node free energy by $6x_i x_j x_k$. A triplet has a unique largest member. The four remaining positions of its six-neighbor shell after accounting for the other two species have reference count law $\pi_r={4\choose r}z^r(1-z)^{4-r}$ with $z=x_k$. The factor six makes the triplet sum a normalized subset of ordered independent draws. It recovers the frozen induction polynomial exactly. This is a local cluster approximation. It does not give a joint distribution on overlapping shells.

Let $\epsilon_0=E$, $\epsilon_{r>0}=F$. With [fixed inherited optical and distance descriptors](../entropy_transfer/fields28.py),

$$
E=-K_e\Delta\alpha_k(f_i-f_j)^2/6,\qquad
F\in\left\{0,\frac{1}{6}\frac{(s_i+s_k)s_j}{s_i+s_j+s_k}
\left[\frac{s_i r_i+s_k r_k}{s_i+s_k}-r_j\right]^2\right\}.
$$

$K_e=1.389354576\times10^6$ J Å/mol, $f$ is effective charge over squared distance and $\Delta\alpha$ is crystal polarizability volume relative to Li. $s_i$ is the repulsive exponential's second derivative at the inherited separation. Minimizing three harmonic penalties over a common displacement, then subtracting the two outer species' existing minimum, gives the positive incremental strain. Division by three assumes one axial contribution. See [springs](../entropy_transfer/results/springs.csv) and [descriptors](../entropy_transfer/sources.md). In LKC, $E=-9223.68$ and the strain case has $F=6024.66$. Optical contrast, coordination, combinatorics and shared geometry are assumptions. These energies are neither fitted charges nor independent evidence for quantum charge transfer.

The local equilibrium minimizes

$$
f(p)=p\cdot\epsilon+RT\sum_r p_r\log(p_r/\pi_r)
$$

on the simplex, optionally subject to $\sum r p_r=4z$. Strict relative entropy convexity ensures a unique distribution for $0<z<1$. Write $a=\exp[(F-E)/(RT)]-1$, $D=1+a(1-y)^4$, $B=1+a(1-y)^3$. Exponential tilting gives $p_r=\mathrm{Bin}(4,y)_r(1+a\,1_{r=0})/D$. Free nodes have $y=z$ and $f=F-RT\log D$. Conserved nodes satisfy $y=zD$, since $\langle r\rangle=4y/D$. The residual $y-zD$ increases from nonpositive to nonnegative and is concave. Newton iteration from zero finds the unique root. Since $1-z=(1-y)B/D$,

$$
f=F+RT[3\ln D-4(1-z)\ln B],\qquad
f_z=4RT\ln B,\qquad
f_{zz}=-12RTa(1-y)^2\frac{D}{B[1+4za(1-y)^3]} .
$$

Endpoint values are continuous limits. Frozen nodes force $p=\pi$ and $f=F+(E-F)(1-z)^4$. The variational ordering is $E\le f_{\rm free}\le f_{\rm conserved}\le f_{\rm frozen}\le F$. In particular, equilibrium relaxation of a fixed set of states can only lower the Gibbs energy relative to the frozen mean. All three functions increase with $z$. Their negative second derivatives in some regions can reduce composition stability.

Differentiating with respect to inverse temperature at fixed $z$ removes the derivative of the optimizing distribution from enthalpy. For conserved nodes the multiplier response projects out the count fluctuation,

$$
H=\langle\epsilon\rangle,\qquad
C_p=\frac{1}{RT^2}\left[\mathrm{Var}(\epsilon)
-\frac{\mathrm{Cov}(\epsilon,r)^2}{\mathrm{Var}(r)}\right].
$$

Here $\mathrm{Cov}(\epsilon,r)=-4zp_0(E-F)$ and $\mathrm{Var}(r)=4z(1+3y-4z)$. Free nodes omit the subtraction. Frozen nodes have zero node heat capacity. The expression is nonnegative, including the endpoint limit. The full background also depends on temperature, so total stability is checked numerically. Derivatives include the prefactor. For a contribution $g$, the partial is $g+\partial_i g-x\cdot\nabla g$. Thus $\sum x_i d\bar g_i=0$ on a fixed-temperature simplex. The least normalized curvature is the smallest value of $1+v^T(g^E)''v/[RT\sum v_i^2/x_i]$ for nonzero $\sum v_i=0$. Tests use analytic derivatives and independent finite differences.

## 3. Matched controls

[The historical assessment](https://srd.nist.gov/jpcrdreprint/1.555803.pdf#page=7) supplies binary H and S polynomials. Use the printed equations ahead of the rounded Appendix A2 values, notably Eqs. 32–33 on Na–K. SP evaluates the polynomials in $x_j-x_i$ using $P_2(u)=(3u^2-1)/2$, multiplied by $x_ix_j$. This is an RK expansion with a Muggianu continuation. The three terms for Li–Cs come from Eq. 29. The full set is an external historical comparison using shared solids, not a reconstruction of its native solid phase diagram. RK uses only each equimolar interaction $W_{ij}=H_{ij}-TS_{ij}$ after dividing the excess by $x_i x_j$. Six energies and three nonzero entropies remain.

For MQ we use the equal-coordination limit of [Pelton et al.](https://www.crct.polymtl.ca/courses/17-MQM-1.pdf) with $Z=6$ and directed pair probabilities $P$ satisfying $P=P^T$, $P1=x$. For $W_{ii}=0$,

$$
g^E=\min_P\frac{Z}{2}\sum_{ij}P_{ij}
\left[W_{ij}/Z+RT\ln(P_{ij}/x_i x_j)\right].
$$

The random-pair trial recovers RK. This is an input-matched control. An assessed RK coefficient may already contain ordering, so relaxation can double count some stabilization. For a binary $\Delta G_{\rm exchange}=2W_{ij}/Z$. The separate D9 check takes the published $\Delta G=650+0.3T$ directly from [Dixon Eq. 9](https://www.osti.gov/servlets/purl/3028744#page=13). With their Eq. 8 solid and pure functions it recovers the published eutectic within 0.18 K. The ternary and quaternary published comparisons use the authors' own curves and tables.

For $L_{ij}=\exp[b_i+b_j-W_{ij}/(ZRT)]$ solve $Lx=1$ in dimensionless $b$. On present species the entropy minimizer is unique and $P_{ij}=x_ix_jL_{ij}$. At zero fraction use the limiting insertion equation. Set $Q_{ij}=L_{ij}x_j$, $e_{ij}=H_{ij}/Z$. The partial Gibbs vector is $ZRT b$. The partial enthalpy is $Zh$ where $(I+Q)h=(Q\odot e)1$. The partial heat vector is $Z(I+Q)^{-1}[Q\odot(h_i+h_j-e_{ij})^2]1/(RT^2)$. The composition Hessian on tangent directions is $-ZRT(I+Q)^{-1}L$. These formulas share the same constrained fluctuation principle as the nodes.

## 4. Crystal support and fixed-weight certificates

Use pure liquid gauge. $F_i$ denotes pure liquid minus solid and $\mu^s$ refers to the solid plane relative to pure crystals. With all-solid phase rows $A$ and feed $b$, positive amounts $A^{-T}b$ and no lower crystal ensure support. Replacing an amount $\eta$ by trial liquid $y$ leaves $A^{-T}(b-\eta y)$ and changes Gibbs energy by $\eta D_t(y)$ with

$$
D_t(y)=g^E(y,t)+Rt\sum y_i\ln y_i+y\cdot(F-\mu^s).
$$

The code computes the largest feasible amount for each witness and feed, reporting their minimum. No minimum amount is required for this test. A negative value is decisive even if the trial liquid can further separate. If the observed event is later than first liquid, the lower-bound argument no longer applies.

The reference phases are L, a Na-rich substitutional solid, a K-rich substitutional solid, and LC. Henry energies of 18895 and 24770 J/mol give $u=e^{-18895/Rt}$ and $v=(1-u)e^{-24770/Rt}$ in the two hosts. The potentials are $(0,Rt\ln(1-u),Rt\ln(1-v),2G^{s}_{form,LC})$. LC formation is per mole of component salts. The K–Cs solid has excess $y(1-y)(11300+50000y^2)$ with K fraction $y$. The two convex end branches use log odds. Across the omitted interval $[.45,.99]$, a 0.001 grid and a derivative bound $Rt\ln99+61300+|\mu_K^{eff}-\mu_C|$ exclude hidden deeper states at the tested temperatures.

Joint substitution replaces the K potential in the K–Cs minimization by $Rt\ln[\exp(\mu_K/Rt)+\exp((\mu_N-24770)/Rt)]$ when Na occupancy is below the ½ cap, verified here. An alternative suppresses all substitutions. The 11 reference choices include SP or Dixon pure functions, the original entropy alignment, fixed historical LC, carried harmonic alternatives, differential or direct Dixon functions, high-temperature allotrope only and an additive heat-capacity variant. See [binary](../entropy_transfer/binary.py), [solid](../entropy_transfer/solid.py) and [phase_reference](../entropy_transfer/phase_reference.py). These alternatives stress the assumptions, without assigning probability to them. Two additional cases suppress LC, replacing it with the Cs-rich solution and recomputing the all-solid support. They are outside the cycle and shared-compound insertion premise.

Pressure inversion at $U=.043$, $T=900$ K uses $p=p_1^*a+n p_2^*a^2$ with $a=U\exp[M/(RT)]$. Default $n=2$ counts Cs equivalents. The two pure pressures are 30.395 and 3.982 Pa. Alternate rows use molecule counts, omit dimer, or change pure reference. See [vapor28](../entropy_transfer/vapor28.py). Pointwise Gibbs mixing with constant nonnegative weights summing to one makes every $D$, $M$, and pure or line-compound drive affine. For any probability vector $\alpha$ over trial liquids and nonnegative $a$,

$$
B=\sum_y\alpha_y D_t(y)-a(M-M_+)
$$

must be nonnegative under both premises. The linear program only selects witnesses and multipliers for checking these inequalities. It optimizes no physical parameters or model weights. A common thermal shift applies additively to the 68 network and electronic variants. We evaluate the worst vertex and the worst shift independently, then compare with the three controls with zero shift. The 468 trial compositions suffice for the negative results. An inconclusive bound cannot certify existence. The explicit rounded inequalities in the report are recalculated directly across every vertex by the tests.

Panel **original** includes the 44 previous electronic and induction variants. **network** adds five variants to reach 49. **trees** adds 19 distinct older trees after removing the trace and frozen-strain duplicates. **all** adds SP, RK and MQ. The forest is a mathematical superset for exclusion. We did not build a many-coefficient mixture. Dynamic weights introduce partial derivatives and are outside this argument. In joined.csv allowance 0 tests the upper 732.5 K liquid at 10 mol%, positive values also require the ternary liquid at 661.2 K plus the indicated allowance, and −1 tests the 691.2 K ternary alone. A positive drive to a reference solid contradicts homogeneous equilibrium. All tests use the shared standard unless a case is explicitly identified.

## 5. The thermodynamic cycle

Let $X=(.455,0,.30,.245)$, $y=(1-z)X+ze_N$. Define the ternary competitor $S_X=.210 L+.300 K+.490 LC$ with pure L, pure K and stoichiometric LC. Its energy in the liquid gauge is $-Q_h$, where $Q_h=.210 F_L+.300 F_K+.490 (g^{l,*}_{LC}-g^s_{LC})$ and the last pure-liquid standard is the average of LiF and CsF. A homogeneous liquid stable at $X,h$ must have $B_h=g^E(X,h)+Rh\sum X_i\ln X_i+Q_h\le0$. Therefore

$$
D_t(y)-(1-z)(t/h) B_h \ge 0
$$

whenever the quaternary feed can stay all solid through $t$. The trial need not be an equilibrium composition. The sign requires neither a particular ternary reaction nor a heat-capacity ceiling. Multiplication by $t/h$ cancels any common linear-in-temperature shift in the Li, K and LC terms for the balanced part of the reaction that uses the same references. Formation enthalpy and heat capacity survive through the thermal increment. A stronger all-solid solution can modify the remaining Na and K terms. Full offsets are recomputed. At $t=659.15$, $h=661.2$, $z=.035$, the maximum over the 29,991 liquid vertices and all 33 cases is −132.28 J/mol. A common increase of the low gap by that amount, or relief of the ternary condition by 137.51 J/mol, would exhaust this witness. The sign is independently checked by evaluating the ternary restriction on three species instead of embedding it in four.

## 6. An infinite class of symbolic gates

For a separate test assume the exact ternary tie, a common stoichiometric L and LC solid, a K chemical potential bounded above by pure K along the continued ternary plane, and an effective enthalpy relative to that plane between zero and $H_{\max}$. Integration of $d(D/T)/dT=-H/T^2$ gives $D_t(X)\le\delta=-X_K\mu_K^s+H_{\max}\max(0,1-t/h)$. For $A=F_N-\mu_N^s$,

$$
D_t(y)=(1-z)D_t(X)+z(A+I)+Rt[z\ln z+(1-z)\ln(1-z)],\quad
I=[g^E(y,t)-(1-z)g^E(X,t)]/z .
$$

Maximizing the necessary lower bound on $I$ from $D_t(y)\ge0$ gives $z_*=1-\exp[-\delta/(Rt)]$ and $I(z_*)\ge-Rt\ln z_*-A$. No constancy in $z$ of $I$ is assumed. We take the largest $A$ and largest K penalty independently. This is conservative even when the extremes belong to different references.

Now allow an arbitrary function $f_{ijk}(x_k,t)$ per node with the same triplet prefactor, monotone nondecreasing in $x_k$, bounded below by its isolated $E$ and above by $F+(E-F)(1-x_k)^4$ using the one-axis strain maximum. These restrictions hold for both choices of strain and all three partition rules. They hold for infinitely many other smooth laws satisfying the inequalities. In particular the comparison is with a fixed strain ceiling. For any triplet containing Na the contribution to $I$ is bounded above by $6y_i y_j y_k [F+(E-F)(1-y_k)^4]/z$. For the only triplet without Na, write $s=1-z$ and $P=6X_LX_KX_C$. Its contribution obeys

$$
\frac{P}{z}[s^3 f(sX_C,t)-s f(X_C,t)]
\le \frac{P}{z}(s^3-s)f(X_C,t)
\le P s(1+s)(-E).
$$

Add the two bounds to the maximum background increment over the archived 441 cases. Using $F$ alone instead of the frozen mean for the Na-containing terms gives the wider **monotone** class. The **prior** and **monotone** columns in insertion.csv distinguish them. The **union** in budgets.csv takes the larger of the prior-class and finite-library upper bounds pointwise. At fixed $z$, inserting this upper bound in the gap gives necessary lower bounds on $h$ for two assumed ceilings and on the ceiling for fixed $h$. The best listed witness is selected from 0.005 through 0.12 in steps of 0.005. Composition shifts in face.csv hold the tie temperature fixed and exchange two components in six directions. These discrete sensitivities do not bound a continuous uncertainty region.

At 659.15 K with the ternary tie at 661.2 K, the finite library alone requires a ceiling of at least 57.78 kJ/mol. The wider union requires at least 42.59 kJ/mol. The cycle and this analytic result are distinct. The cycle tests specific temperature dependencies without prescribing the ternary tie or effective enthalpy. The analytic result reaches an infinite set of gates at the cost of the additional assumptions. Neither result is a universal exclusion of electrolyte models.
