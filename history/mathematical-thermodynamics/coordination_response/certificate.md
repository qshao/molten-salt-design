# Bounds for the homogeneous liquid

[certify.py](certify.py) checks inequalities by interval arithmetic at the central parameter set. The domain is 732–1360 K and the whole closed mole-fraction triangle, taking composition derivatives on the open simplex with limits to faces. The 732 K endpoint gives a small buffer for the invariant-point calculation. The parent recommended lower temperature is 732.9 K. A convex liquid continuation can still freeze. The proof concerns this liquid function, without a comparison to every possible solid. Section 6 extends the anchored check to two parameter boxes covering all 441 scenarios. Future model changes require fresh checks.

All statements about positivity are in the mathematical model. External parameters and computed molecular constants, including the gaps in population.py, are treated as fixed inputs. Each scalar read through scalar() is widened by $10^{-11}$ before interval evaluation. The checks use mpmath.iv with 30 decimal places. The CSV rounds bounds to floating point for display. Keep Python assertions enabled.

## Common variables

Write the interaction in units of $RT$ as

$$
 f=\pi^T K x,\quad D=\sum x_i w_i,\quad
 \pi_i=x_iw_i/D,\quad K_{ij}=2F_{ij}/(RT),\quad K_{ii}=0.
$$

The weights depend on mean counts $z_i$ with $p_i=w'_i$ and $q_i=w''_i$ here denoting count derivatives. In these notes $L_i=((Kx)_i-f)/D$, $L=1.59$. All entries of $K$ are inside $[-1.44,0.15]$. To enclose the three distinct entries, each assessed equimolar enthalpy is negative, so $F/(RT)$ increases by Gibbs–Helmholtz. For LiF–KF the ordering term in $H$ is nonpositive and the vibrational term has magnitude at most $R\sum|\Delta\theta|$. Indeed the magnitude of the derivative of $\theta/(\exp(\theta/T)-1)$ is at most one, as follows from $e^u\ge 1+u$. At each 4 K cell boundary, the positive ordering root is isolated using 31 verified bisections. The strictly concave fixed-point residual is positive at zero and negative at one. Its stable root is unique on this branch. A positive bias favors positive order over the reflected negative order.

## 1. A unique coordination equilibrium

For a given mean count the least relative entropy is that of an exponential tilt of the finite reference distribution. Differentiation in its natural field gives $dz_i/d\theta_i=V_i$, the count variance. The cost has second derivative $1/V_i$. In units of $RT$ and after scaling both index directions by $1/\sqrt{x_i}$, the count Hessian is

$$
 M_{ij}=\delta_{ij}(1/V_i+q_i L_i)
 -\sqrt{x_i x_j}\,p_i p_j (L_i+L_j)/D .
$$

Use $D\ge d=\min w_i$ over the box and $|L_i|\le L/d$. Put $a_i=1/V_i^{\max}-|q_i|_{\max}L/d$ and $r_0=(2L/d^2)\max_i(p_i^2/a_i)$. Cauchy–Schwarz gives $M\succeq(1-r_0)\operatorname{diag}(a_i)$. On the entire support use $V_i^{\max}=(n_{\max}-n_{\min})^2/4$. Both descriptor conventions give $a_i>0$ and $(1-r_0)\min a_i>0.070$. The cost derivative diverges at the ends of each nontrivial support and the interaction gradient is bounded. Thus there is a unique interior minimum for each present species. At a face, absent species mean the corresponding insertion limits. The original free energy is independent of their populations exactly on that face.

The stationarity equation $|\theta_i-\theta_i^0|\le p_i^{\max} L/d$ encloses every relaxed state. Intersecting this enclosure with the site distributions gives tighter bounds on $w,p,q,V$ for composition stability. The code uses total monotonicity of the mean with field and a 160-interval cover of each field range for the variance. It also covers zero, reversed and single-ion gap controls for the rescaled family. The unscaled family covers the direct histogram tilt.

## 2. Stability against composition fluctuations

For $\sum_i \delta x_i=0$, write $u_i=\delta x_i/x_i$, $I=\sum x_i u_i^2$. The second variation of ideal mixing in units of $RT$ equals $I$. Normalize $I=1$.

### Fixed-population interaction

The extensive interaction is the perspective of $\frac12\pi^T A\pi$ with $A_{ij}=K_{ij}(1/w_i+1/w_j)$. Its second variation is $D\,\delta\pi^TA\,\delta\pi$. For a vector $v$ of sum zero, $\sum v_i^2/\pi_i\ge(\sum|v_i|)^2\ge 2\|v\|_2^2$, the last inequality following by separating positive and negative entries. Also $D\sum\delta\pi_i^2/\pi_i=D\,{\rm Var}_\pi(u)\le W=\max w_i$. Therefore a sufficient lower bound is $-0.41$ if $A+(2\times 0.41/W)\mathbb I$ is positive on the tangent plane. The script tests both leading minors in the basis $(1,0,-1),(0,1,-1)$ for each thermal enclosure. The matrix is affine in the inverse weights. Positivity at all eight box corners suffices by convexity of the positive cone. The enclosing boxes also include the fixed and density-based weights.

### Ternary entropy

Set $k=x_K$, $m=1-k$, $b=x_{\rm Li}/m$, $F=m^2 k^3$, $c=20|\lambda|$. The term is $-cF b(1-b)$. The ideal metric splits into $(\delta k)^2/(mk)+m(\delta b)^2/[b(1-b)]$. On a straight composition line $\delta^2 b=2\delta b\,\delta k/m$. In the normalized metric the $bb$ entry is nonnegative. The adverse $kk$ entry is bounded in magnitude by $c\max(F'',0)km/4$ and the off-diagonal by $cm k^{5/2}|3-4k|/4$, using $|(1-2b)\sqrt{b(1-b)}|\le1/4$. On 2048 intervals in $k$ the sum of these two bounds is below 0.15. For a missing motif the contribution vanishes.

### Relaxation of the internal counts

The additional loss of curvature from eliminating $z$ is the Schur complement $v^T M^{-1}v$ where $v_i=\sqrt{x_i} p_i \delta L_i$. With $s=W/d$ and $\alpha=\delta D/D$, the derivative satisfies

$$
 D\,\delta L_i=(K\delta x)_i-\pi^T K\delta x
 -(\delta\pi)^T K x-\alpha((Kx)_i-f).
$$

Each $(K\delta x)_i$ is a covariance under $x$ and has magnitude at most $L/2$. The first two terms together have mean zero under $\pi$ and root mean square at most $L/2$. The third is a constant across $i$ of magnitude at most $(L/2)\sqrt{s}$ by Cauchy–Schwarz under $\pi$. The last term has root mean square at most $(L/2)(s-1)$ since $|\delta D|\le (W-d)/2$. Combining by orthogonality and the triangle inequality, and using the tighter $a_i,r_0$ of the stationary box,

$$
 v^T M^{-1}v \le
 \frac{\max_i [p_i^2/(a_i d w_i)]}{1-r_0}
 \left[\frac L2(\sqrt{1+s}+s-1)\right]^2.
$$

This bound is below 0.063 for both relaxed families. The minimum relative curvature is therefore above $1-0.41-0.15-0.063=0.377$. Prescribed populations have no Schur loss. These are conservative lower bounds for all compositions. The separate sampled calculation estimates the actual margin.

## 3. Positivity of heat capacity

The pure baseline exceeds 64 J/mol/K. The fixed-weight pair sum in excess heat has a lower bound of −4 J/mol/K. LiF–NaF has positive constant heat, NaF–KF zero, and LiF–KF has nonnegative ordering heat and a band contribution bounded below by −2 using a 64-interval cover. The factor $2(\pi_i x_j+\pi_j x_i)$ never exceeds 2. The motif stores no heat.

With relaxation the site contribution is a nonnegative square minus the reference populations' heat. The explicit reference bound is below 45 J/mol/K by a 250-interval cover. The total therefore exceeds 15 J/mol/K. For prescribed weights let dots denote logarithmic temperature derivatives, and write $\ell=\max|\dot w_i/w_i|<0.30$, $b=\max|\ddot w_i/w_i|<0.50$. Interval evaluation uses the third cumulant and the linear density proxy. In the weighted average, a first derivative of the weights alone contributes at most $\ell$ times the range of the averaged entries. A second derivative contributes at most $(b+2\ell^2)$ times their range. Twice the maximum absolute equimolar enthalpy is below 19600 J/mol by the oscillator bound above, $|m|\le 1$ for spin order and the declared constants. Since all three enthalpies are negative the range including the diagonal is bounded by this same number. Hence the prescribed total exceeds

$$
 64-4-2(0.30)(19600)/732 - R L(0.30+0.50+2(0.30)^2)>30
 \quad{\rm J\,mol^{-1} K^{-1}}.
$$

No thermodynamic requirement was imposed on the sign of excess heat alone or on its monotonicity. The central certificate does not impose agreement with any measured heat capacity.

## 4. Extension to the weighted mixed-neighborhood field

[field_bound.py](field_bound.py) additionally certifies **weighted_field**, with temperature-independent contact weights and a distribution of temperature-dependent environments. No other gated variants are included in this certificate. The field changes the LiF–KF spin term only. Its fixed-field reference uses a sharper loss of 0.30 by the same projected matrix test with fixed weights.

Let $(a,b,k)=\pi$, let $q_n$ be the probability of $n$ paths, $P_n=1-(1-a)^n-(1-k)^n+b^n$ and $P=\sum q_nP_n$. The equimolar binary value is $P_*$ at $a=r=w_{\rm Li}/(w_{\rm Li}+w_{\rm K}), b=0$. With $n=6,\ldots,13$, $P_*>0.965$ throughout. The bias is $H=hP/P_*$ in kelvin. Define $\phi(H)=F_{\rm ord}(T,H)/(RT)$ and $B=\phi(H)-\phi(h)$. The extensive correction is the perspective of $2(1/w_{\rm Li}+1/w_{\rm K})akB$ in weighted coordinates. As above, $D\sum(\delta\pi_i)^2/\pi_i\le W$ for a unit ideal direction. Work first along a straight line in $\pi$ with $\sum(\delta\pi_i)^2/\pi_i=1$.

- $\phi'=-m/T$ and $\phi''=-(1-m^2)/(T^2 D_m)$ where $D_m=1-J(1-m^2)/T$. The susceptibility satisfies $0\le H\,dm/dH\le m\le1$. To see this, use $H=T\operatorname{atanh}m-Jm$ and $(1-m^2)\operatorname{atanh}m\le m$.
- $P_n\le1-2^{1-n}$ and $r^n+(1-r)^n\le 2\times 2^{1-n}$ for these counts, giving $|P-P_*|\le1-P$. Also $|\delta^2(ak)|=2|\delta a\,\delta k|\le1/2$ by Cauchy–Schwarz and $a+k\le1$. The squared first derivative is bounded by $V=ak(a+k-4ak)$ by using the categorical variance of $(k,0,a)$.
- For a fixed $n$, the derivative of a probability under independent draws is the covariance of its indicator with the sum of the $n$ label scores $\delta\pi_i/\pi_i$. The latter has variance $n$. Thus $|\delta P_n|\le\sqrt{nP_n(1-P_n)}$. Moreover $(\delta P)^2/P\le\sum q_n n(1-P_n)$ by weighted Cauchy–Schwarz. Only the positive part of $\delta^2 P_n$ costs stability because $\phi'\le0$. It is bounded by $n(n-1)b^{n-1}(1-b)$ from the term $b^n$.

Together the adverse second derivative of $akB$ is at most $h/(TP_*)$ times the expectation of

$$
 (1-P_n)/2+2\sqrt{V nP_n(1-P_n)}
 +ak n(n-1)b^{n-1}(1-b)+ak n(1-P_n).
$$

Recursive interval subdivision in $(a,k)$ bounds this expression by 1.44 for every count. Returning to a unit ideal direction in $x$, the total possible loss is $1.44\times 2W(1/w_{\rm Li}+1/w_{\rm K})h/(TP_*)<0.515$. Together with the reference and motif, the liquid curvature is above 0.035 in ideal units. The upper bounds hold for arbitrary probabilities on the listed support at each temperature. The proof includes each interior point, with face restrictions by continuity.

For heat capacity the variable-bias spin term per contact contributes

$$
 C_{\rm spin}=R\frac{1-m^2}{D_m}
 \left(\frac{H+Jm-\dot H}{T}\right)^2+
 Rm\,(\ddot H-\dot H)/T.
$$

The first term is nonnegative. For $r_T=P/P_*$, the code bounds $|\dot r_T|$ and $|\ddot r_T|$ using the first two derivatives of the normalized path distribution. Each derivative vector sums to zero and its contribution to an expectation is bounded by half its absolute sum times the range of the observable. The range is at most one for $P$ and $1-0.965$ for $P_*$. Apply the product rule to $P_* r_T=P$ and multiply the adverse heat bound by the maximal contact factor $2W(1/w_{\rm Li}+1/w_{\rm K})/4$. This costs less than 3.48 J/mol/K. Using the same pure and vibrational estimates leaves more than 56.5 J/mol/K.

At the absent-pair limit $P=0$ the response of a hypothetical free spin becomes singular at $T=J$. Its weight is zero. At criticality $m$ scales as $H^{1/3}$ and the contact-weighted singular part of the free energy vanishes at least as fast as the missing fraction raised to $7/3$. The curvature contribution from this part goes to zero. For the partial enthalpy of an inserted species the one-sided limit uses the ordered positive zero-field branch below $J$ and zero order at or above it. This defines the pure-limit convention in environment.py. It does not guarantee regular derivatives of every order at the face.

## 5. Anchored field

In **anchored_field** the fixed-weight reference is augmented by a difference of two *dimensionless* corrections. If the weighted-field change in energy is $D_g(T,x)$, add

$$
 D_g(T,x)-(T/T_a)D_g(T_a,x),\qquad T_a=764.976822\ {\rm K}.
$$

The second term is a composition-dependent entropy change. It preserves the standard at every pure limit, gives zero change in all chemical potentials at $T_a$ relative to the original fixed model, and leaves the weighted-field heat capacity and enthalpy intact. This post hoc hypothesis fixes an integration constant from the existing Gibbs surface. It is a physical model choice that changes chemical potentials away from $T_a$. Only the equimolar Gibbs level was an original input. Adopting the remaining surface at $T_a$ assumes the older model already gives the correct compositional dependence there.

The proof needs a two-sided bound because the anchored term has reversed sign. [anchored_bound.py](anchored_bound.py) uses the following refinement of Section 4. Denote $A=ak$. For a unit direction in the ideal metric, the linear forms $\delta A$ and $\delta P_n$ have representative vectors given by the gradients centered using $\pi$ and multiplied componentwise by $\sqrt\pi$. Their squared norms are $V$ above and

$$
 V_p= a d_a^2+k d_k^2-(a d_a+k d_k)^2,\qquad
 d_i=n[(1-i)^{n-1}-b^{n-1}],\quad i=a,k.
$$

Their inner product is $C=ak[(1-2a)d_a+(1-2k)d_k]$. For any two linear forms with vectors $u,v$, the two nonzero candidate eigenvalues of $uv^T+vu^T$ are $u^Tv\pm\|u\|\|v\|$. Thus $2\delta A\,\delta P_n$ lies between $C\pm\sqrt{V V_p}$. Similarly $\delta^2 A$ lies between $-A\pm L_a$ with $L_a=\sqrt{ak(1-a)(1-k)}$.

Let $z=P_{*,n}-P_n$. From the mean value theorem, the sign of $B$ is that of the *average* of $z$, with one common multiplier in $[0,h/(T P_*)]$. Apply the same multiplier inside the sum. In units $h/(TP_*)$, the following bounds apply term by term and hence after averaging. The losses of curvature for the direct and reversed corrections are respectively bounded by

$$
\begin{aligned}
 U_n={}&\max[0,z(L_a+A),-z(L_a-A)] + \sqrt{V V_p}+C\\
 &+ A n(n-1)b^{n-1}(1-b)+ A\min[V_p/P_n,n(1-P_n)],\\
 W_n={}&\max[0,z(L_a-A),-z(L_a+A)] + \sqrt{V V_p}-C\\
 &+ A n(n-1)[a(1-a)^{n-1}+k(1-k)^{n-1}].
\end{aligned}
$$

The last term of $U_n$ uses weighted Cauchy–Schwarz as in Section 4. Use its second option at zero. The reversed correction has a nonnegative susceptibility term and only needs the negative part of $\delta^2P_n$. Interval subdivision gives $U_n<0.94$ and $W_n<0.48$ for every count. The additional losses after undoing the perspective are at most 0.33576 and 0.16406. The remaining relative margin is greater than 0.050. The certificate applies to the central model with the fixed anchor and its original contact weights. A separate grid of numerical Hessians is much less conservative.

## 6. Anchored field over continuous parameter boxes

[envelope.py](envelope.py) covers all 441 sensitivity cases by two rectangular boxes. The other pairs, optical bands, contact weights and ternary coefficient stay fixed. The same anchor temperature is used in every case, with each scenario's own reference surface. The proof below applies at every point of either box, including combinations absent from the original perturbation grid.

|$U$ in J/mol|$h$ in K|$J$ in K|Grid cases|Pair bound $B_0$|Total heat floor in J/mol/K|
|---|---|---|---:|---:|---:|
|−3965 to −3520|21 to 95|980 to 1196|428|1.25|54.29|
|−3740 to −3616|95 to 105|980 to 1027|13|1.04|53.69|

**Pair term.** In weighted coordinates write the off-diagonal entries of the matrix in Section 2 as $e=A_{01}, f=A_{02}, l=A_{12}$. Here $f<0$. Eliminate the K direction by $\delta k=-\delta a-\delta b$. Complete the square to give

$$
 \delta\pi^T A\delta\pi
 =2[-f(\delta a)^2+(e-f-l)\delta a\delta b-l(\delta b)^2]
 \ \ge -2\left(l+\frac{(e-f-l)^2}{-4f}\right)(\delta b)^2 .
$$

The equilibrium derivatives of the dimensionless ordering free energy with respect to $h$ and $J$ are $-m/T$ and $-m^2/(2T)$. The derivative with respect to $U$ for the whole equimolar term in $RT$ units is positive. Negative enthalpy throughout the box again gives monotonicity in temperature of $F/(RT)$. Thus each endpoint of a 4 K cell needs only one corner of the parameter box for each extremum. The loss is convex in $f<0$ because it is a supremum of affine functions of $f$ over the Li displacement. Testing both ends of the enclosed $f$ range bounds it throughout. After multiplying by $W$, the absolute adverse coefficient is at most $B_0$ as recorded in [box_limits.csv](results/box_limits.csv). Since $(\delta b)^2\le b(1-b)$ in a unit ideal direction in weighted coordinates, this loss vanishes at the LiF–KF edge. That feature makes the joint bound tighter than separate uniform maxima.

**Spin term.** For $s=J/T$ and $v=1-m^2$ the susceptibility factor obeys

$$
 H\,dm/dH=\frac{(\operatorname{atanh} m-sm)v}{1-sv}\le0.32 .
$$

At fixed $m$ the derivative in $s$ has the sign of $v\operatorname{atanh}m-m\le0$. Replacing $s$ with 0.72, below $980/1360$, only increases the expression on the stable branch. We enclose $0\le m\le0.99$ by 1024 intervals. For $d=1-m\le0.01$ the bound $d\log(2/d)/(1-1.44d)$ increases with $d$ and is below 0.32. Hence replace the last term of $U_n$ in Section 5 by 0.32 times that term to obtain $\widetilde U_n$.

**Joint bound.** Write $S=2W(1/w_{\rm Li}+1/w_{\rm K})$, $p_0=1-r^6-(1-r)^6$. Subdivision over the weighted composition triangle verifies for every count and both boxes

$$
\begin{aligned}
0.65 B_0 b(1-b) + \frac{S h_{\max}}{732 p_0}\widetilde U_n &<0.540,\\
0.35 B_0 b(1-b) + \frac{S h_{\max}}{T_a p_0} W_n &<0.305 .
\end{aligned}
$$

The split of the bound is an arithmetic convenience. Neither fraction enters the model. Both bounds are symmetric in $a,k$, so only one half-triangle is required. Each inequality can be averaged with its own path probabilities. Repeating Section 2's motif calculation gives a loss below 0.140. Thus the ideal-relative curvature is greater than $1-0.540-0.305-0.140=0.015$ everywhere. The heat proof in Section 4 scales its adverse term linearly with the maximum $h$ in each box. It uses the actual count distribution and its temperature derivatives. Both results also hold with **anchored_frozen** because the same path counts are allowed and both thermal derivatives of the distribution vanish.

The bound is conservative. [scenario_shapes.csv](results/scenario_shapes.csv) tests 91 compositions with both LiF and KF present at 33 temperatures in each scenario. The LiF–NaF and NaF–KF faces retain the original restricted properties. A separate test counts extrema on 99 interior binary compositions spaced 0.01 apart, adding pure enthalpy endpoints, and 163 temperatures from 732.9 to 1360 K. These extrema counts and peak locations are numerical observations. A continuous convexity bound alone cannot rule out extra heat-capacity peaks.
