# Derivations | Working notes

## Overlap and the statistical reference

The global amount unit is one neutral formula, e.g. one LiCl. For monovalent common-halide liquids, cation fractions x also count formula fractions. A symmetric ordered edge allocation M has both margins x, hence sums to 1. Each directed edge is a cation pair with halide environments integrated out. The effective number of edges meeting a cation, d, counts cation–cation links in this statistical graph. It need not equal the microscopic coordination number z for cation–anion binding. This is a quasichemical or Bethe approximation. Compare [Pelton et al. Eq. 10](https://www.crct.polymtl.ca/courses/17-MQM-1.pdf#page=3). Its entropy can be unphysical if the graph is overconstrained, especially for d > 2. It does not prove that the predicted distribution can be realized in a melt.

Write the interaction partition of each edge before division among shared contacts as Z_ij. Its log, after pure subtraction, is L_ij = ln Z_ij − (ln Z_ii+ln Z_jj)/2. Direct interactions have ln Z = −w/(RT). A closed environment has U = w − (I_i+I_j)/z and Z = 1 + exp(−U/RT)/(z−1), so the conditional expectation of energy is U times the probability of closure. These are the Study 35 choices. The primary sharing assumption preserves the total random-contact energy as d changes. Use K_ij = exp(L_ij/d), with diagonal one, equivalent to sharing the **free energy** equally among d contacts.

    g/(RT) = Σ x ln x + (d/2) min_M Σ M_ij ln[M_ij/(x_i x_j K_ij)]

At equilibrium M_ij = b_i K_ij b_j. Mixing potentials are μ_i/RT = ln x_i + d ln(b_i/x_i). The d=1 limit recovers Study 35 exactly. Random allocation gives M = xxᵀ and excess Gibbs energy −RT xᵀLx/2. Its excess chemical potential vector is −RT[Lx−(xᵀLx)/2]. The primary sharing form changes ordering at fixed random limit. For sensitivity, put the factor 1/d on each microscopic energy before taking log Z (independent links), or omit the division entirely (full energy per link). These hypotheses have different random limits and heat storage. Shared closure probabilities should not be added across edges as though all represented distinct ions.

With a vector x in the open simplex and D a matrix of tangent directions, the composition Hessian on this tangent space is

    RT Dᵀ[(1−d) diag(1/x) + d (diag x + M)⁻¹] D .

Differentiate M1 = x to obtain this identity. Put A = diag(1/√x) M diag(1/√x) and restrict to the subspace perpendicular to √x. For each eigenvalue λ there, the dimensionless curvature relative to ideal is 1−d+d/(1+λ). With a positive kernel all nonprincipal eigenvalues lie strictly between −1 and 1. Thus d≤2 guarantees positive composition curvature. For d>2, require λ_max < 1/(d−1). For a binary with unlike weight K≥1 the nonprincipal eigenvalue is nonpositive at all interior compositions, hence no instability on that edge. Multicomponent curvature must still be checked.

A second diagnostic is the pair configurational entropy per R,

    −Σ x ln x − (d/2) Σ M ln[M/(xxᵀ)] .

Its sign is independent of internal contributions from Z. Mutual information cannot exceed the single-site entropy, so d≤2 suffices for nonnegativity. Large d and nearly ordered edges can violate this bound. Salt-specific internal energy, formation or vibrational terms may contribute to the total entropy but do not repair a negative count of graph configurations.

## Necessary chloride condition

At fixed compositions with x_i>1/2, probability conservation forces M_ii=b_i²≥2x_i−1. Therefore

    μ_i ≥ RT [ln x_i + (d/2) ln((2x_i−1)/x_i²)].

Liquid stability against precipitation of pure i requires Δg_fus,i + μ_i ≤ 0. This condition is independent of all contact energies, but depends on the counted entropy and the absence of composition dependence in K. Positive results even with the lower bound exclude that class for the test at its nominal x and T. It does not exclude all association models. Tolerances in reported concentrations and temperatures matter. This is especially important near x_i=1/2. The d→∞ random limit lacks this finite-d exclusion.

## Mixed solids

At fixed liquid composition, let D_i be μ_i^mix plus the pure fusion Gibbs energy, referenced to the crystal structure used in a solution. A solid containing fractions (1−y,y) on a binary face competes through the maximum over y of (1−y)D_0 + y D_1 − g_mix,solid(y,T). A positive maximum means precipitation is favorable. The liquidus is the first crossing when cooling, considering every competitor. Pure phases are endpoints. Use a separate pure CsCl correction below its solid transition. A stoichiometric solid with formation energy relative to the pure liquids competes through y⋅μ^mix−Δg_form. No additional pure fusion is added to that compound.

For regular or subregular solids write g_mix,solid = RT[(1−y)ln(1−y)+y ln y]+y(1−y)(A+By). The curvature RT/[y(1−y)]+2(B−A)−6By is strictly convex and has at most two zeros, so enumerating increasing branches of the first derivative with endpoints captures all global optima. For dilute solutions use the individual constant Henry penalty as yW in addition to ideal mixing. The primary screen caps y at the reported near-eutectic fraction. Release this cap as a sensitivity. Multicomponent liquids here have only pure, binary and line-compound solid competitors. This gives a lower bound on precipitation temperature if additional solids would be stable on cooling and all retained thermodynamics are held fixed.
## Sign of an unlike interaction

For a binary, the off-diagonal contact frequency m satisfies m² = K²(x₁−m)(x₂−m). For K≥1 we have m≥x₁x₂ and therefore b_i² = x_i−m ≤ x_i². Every μ_i^ex = dRT ln(b_i/x_i) is then nonpositive. All solid driving energies are convex combinations of those potentials plus terms independent of the liquid law. Under those hypotheses the ideal liquid has the largest driving energy at every temperature. In particular, where even ideal is undersaturated, no attraction-only kernel can produce saturation. This also applies to the random-contact limit with L≥0. The sign criterion is on K including pure subtraction. A negative bare w does not by itself establish K≥1 in a two-state model. The test is conditioned on the assumed solid phases and standards, not a universal statement about the bare intermolecular potential. A new mixed solid can evade the limit. A change of branch, a missing crystal competitor, or inconsistent experimental assignments need examination before inferring a positive liquid term.
## An enthalpy-conditioned ceiling on heat from rearranging pairs

Take a binary with temperature-independent coordination degree d and a single energy h per unlike edge relative to like edges. Put Y=min(x,1−x), p=2m the fraction of unlike edges, p₀=2x(1−x) and pₘ=2Y. Let a=ln K=−h/(RT)+s/R for an optional constant edge entropy s. Differentiate ln m − ½ ln[(x−m)(1−x−m)] = a. Then

    dp/da = p/[1 + m/(2(x−m)) + m/(2(1−x−m))]
           ≤ p/(1+exp a) ≤ exp(a)/(1+exp a)² ≤ 1/4 .

The first inequality follows by arithmetic-geometric means. For the second, m/(exp a)=√[(x−m)(1−x−m)]≤1/2−m. The inequalities up to the final logistic maximum are equalities at x=1/2. The factor 1/4 is uniform over all compositions. With fixed h and s there is no internal excess capacity within an edge. Hence

    H^E = d h p/2,        Cp^E = d h² (dp/da)/(2RT²).

Suppose a reference mixing enthalpy H*<0 is available at the same composition, potentially at a different temperature. For s=0, p*≥p₀. Use p≤pₘ to obtain

    Cp^E ≤ (|H*|/T) (pₘ/p₀) max_{a≥0} a/(1+exp a)
         = (|H*|/T) (pₘ/p₀) W(1/e).

W is the principal Lambert function. The stationary point satisfies (a−1)exp(a)=1. This bound holds even if the degree d is unknown. For a nonzero constant s such that the contact is still favored at the reference temperature, p*≥p₀, the last derivative inequality gives

    Cp^E ≤ H*²/(2 d R T² p₀²).

The second bound is conditional on preference. A strongly unfavorable entropy can violate p*≥p₀. The expressions are valid for genuinely temperature-independent pair enthalpies and fixed graph entropy, irrespective of how the energy was assigned symbolically. They do not cover thermally populated conformers, a composition-dependent interaction in partial chemical potentials, or varying degree. A positive-weight regression slope is a convex combination of pairwise secants with weights proportional to w_i w_j(T_i−T_j)². Thus evaluating these ceilings at the lowest temperature in each group bounds the entire drop-derived excess slope. A constant pure heat-capacity baseline is assumed. The comparison treats the historical heat correlation as a nominal input without a published width. The inverse check quantifies the magnitude of the heat that would be required even to reach a ceiling at the lower edge of the printed capacity scale.
## A cross-composition exclusion independent of the temperature function

Consider a binary liquid in which exchanging component labels at fixed temperature leaves the excess Gibbs curve g(x) unchanged. Here x refers to the richer salt at the particular point. Suppose also that g is monotone from its equimolar value to zero on the rich half, in either direction, with no reversal. In a symmetric contact model with a common unlike kernel the excess potential of each component is dRT ln(b_i/x_i). For x≥½,

    (b_i/x_i)² = 1 + [x(1−x) − m]/x_i².

Both excess potentials have the same sign. The richer component has smaller absolute excess potential, and g′(x) points away from its equimolar extremum toward zero. For the general argument require that the rich-side excess potential shares the sign of g (or, equivalently here, the equimolar value is at least as extreme and has that sign). The symmetric pair laws satisfy this extra condition. No assumption that K is monotone in temperature, follows a two-state form, or has constant d across temperatures is necessary.

In particular if the rich liquidus requires negative μ^E for LiF at one temperature and positive μ^E for CsF at another, equimolar g/(RT) must reach at least both extremes. The two constraints are at **different bulk compositions**. They are linked only by the shape hypothesis. They are not a same-temperature Gibbs–Duhem contradiction for arbitrary mixtures.

At saturation with the named pure solid i, μ_i^E/(RT)=−Δg_fus,i/(RT)−ln x_i. This expression increases in T when Δh_fus>0 and decreases with x_i. The three reference choices have positive fusion enthalpy throughout the band, checked by the lower bounds in fusion_sign.csv. The resolved DSC rows 4 and 13 give [935.7,940.7] and [938.2,943.2] K for this sensitivity calculation. Treat the 2.5 K combined standard uncertainty as a test scale. Use the least negative Li value and the least positive Cs value, then allow the entire interval 935.7–943.2 K for the change. This relaxes the problem even if the allowed temperatures overlap or change order. The fundamental theorem of calculus and Gibbs–Helmholtz give

    max |Hmix(½,T)| ≥ R × gap / (1/Tlow − 1/Thigh).

For a completely independent ceiling assume the equimolar liquid is homogeneous, with nonnegative total heat capacity between 935.2 K and 1034.1 K. Any total H increment inside this interval is bounded above by the total enthalpy difference across its endpoints. Use the reported equimolar drop means plus multiples of each endpoint scatter, with a common calorimetric reference. The pure liquids' enthalpy increment between each test T and 1024.15 K is nonnegative and at most Cp_max(1024.15−Tlow). The difference of these two increments has magnitude bounded by the greater of their upper bounds. Add the assumed upper bound on |Hmix(½,1024.15 K)|. Thus even a very narrow transition in the liquid is subject to the budget in conflict.csv. The printed temperature statistics, allowed composition shifts, heat-capacity ceiling and enthalpy range are sensitivity assumptions. In particular the 10 kJ/mol allowance is a generous hypothetical bound, not a published experimental uncertainty.

The argument fails for a biased or misassigned event, a solid with nonunit activity, incompatible calorimetric baselines, or an excess function that changes sign or shape across compositions. In a nonideal solid μ_i^E/(RT) acquires an additive ln(a_i^solid). The ideal substitution fraction erasing the need for positive Cs activity is 1−exp(−v_Cs) when the required dimensionless correction v_Cs>0. A solid may contain more or less solute than this ideal estimate. A positive excess contribution in a solid solution reduces the effect of dilution. The diagnostic does not measure solubility.
## Stronger necessary condition with a Henrian solid

The preceding sign test can be sharpened for a binary graph with one composition-independent K(T) and any d≥1, including the random limit. Define e=−g^E(½)/(RT)=d ln[(1+K)/2]/2. With u the rich fraction, w=2u−1≥0, a=1/K, r=√[w²+(1−w²)a²], the fraction of unlike edges p=(1−w²)/(1+r). The partial changes per unit e obey

    ∂(−μ_rich^E/RT)/∂e = [p+(1−u)∂p/∂u]/p(½) = (1−w)(1−w/r) (1+a)/(1+r),
    ∂(−μ_poor^E/RT)/∂e = [p−u ∂p/∂u]/p(½) = (1+w)(1+w/r) (1+a)/(1+r).

These are derivatives at fixed degree, obtained by differentiating the minimized free energy with respect to ln K. The prefactor (1+a)/(1+r) increases with a and decreases with w for 0≤a≤1. The first right side lies in [0,4(1−u)²] for attraction. At the Li-rich observation the pure LiF precipitation condition alone (even if a different solid is also present) therefore forces e≥−v_L/[4(1−u)²] for v_L<0. The calorimetry budget transports a lower bound on e to the CsF-rich observation. Only the value of e at each event is linked. Degree need not be the same at both.

In [solution36.py](solution36.py) subdivide both temperature bands, using the warm end of each first interval, least Li fraction and largest reciprocal-temperature separation. For each second interval, take the smallest lower bound over all first intervals. This leaves e≥0.19 even with ±0.01 concentration changes. Integrate the positive derivatives above only to this lower bound. Over each subinterval in e bound a below by 1/[2 exp(2 e_upper/d_min)−1] and above by 1 for all degrees. For the poor component a valid bound for the factor (1+w/r) uses a=1, i.e. 1+w. Tighten by partitioning 1/d into eight intervals including zero. For each interval the lower bound on (1+w/r) uses smallest w and largest a, while the lower bound on (1+a)/(1+r) uses largest w and smallest a. Take the smallest product over the intervals. For the rich component (1−w/r) decreases with w and increases with a. Upper bounds on exp[(μ_i^mix+Δg_i)/(RT)] then use the cold end of the second interval and the largest concentration in each x subinterval. Test nested meshes to check convergence. These are analytic inequalities evaluated in floating point with reported values rounded outwards.

For A_i=exp[(μ_i^mix+Δg_i)/(RT)] a fully soluble ideal host solid with linear penalty yW on solute j has maximum drive RT ln(A_host + A_j exp(−W/RT)). Restricting the solid composition can only decrease this maximum. Hence W ≤ RT ln[A_j/(1−A_host)] is necessary for saturation for this model with any cap, if A_host<1. At an unrestricted interior optimum, y=1−A_host at coexistence. The inferred minimum y does not apply if a cap is active. A regular solid W y(1−y) differs from the Henrian law and is not excluded by this same W bound. The assessed compound also has negative drive even at the ideal envelope. See [solution_bound.csv](results/solution_bound.csv) for each standard. Analogous historical penalties are scenario values for different salts, never independently measured constants here.
## Elastic cost and local polarization

Use atomic units for electronic inputs and E_h in J/mol for conversion. For the pure contact with preferred separation D_i and Born exponent n_i, consider U_i(r) = −M E_h /r + b_i/r^n_i . Choosing b_i to make U_i'(D_i)=0 gives U_i''(D_i)=M E_h (n_i−1)/D_i³. Here M=1.74756 is the rock-salt Madelung factor. Project one collective radial stiffness over z=6 neighbors to get k_i=U_i''/z. This is an explicit dimensional estimate, not evidence for a particular crystal geometry of the melt. On equimolarizing two individual springs a common distance minimizes ½ [k_i(r−D_i)² + k_j(r−D_j)²]. Twice the cost of the two springs at this minimum is A_ij=(D_i−D_j)²/(1/k_i+1/k_j). In a random liquid the local energy is Σ_{i<j} x_i x_j A_ij. For the alternative of a single coherent radial mode,

    min_r ½ Σ_i x_i k_i(r−D_i)² = ½ Σ_{i<j} x_i x_j k_i k_j (D_i−D_j)² / q,   q=x⋅k .

This exactly recovers the local binary expression at x_i=x_j=½. Interpolate on each edge with fraction η of coherent cost, A(x)=A_local [1−η+η(k_i+k_j)/(2q)]. Test no sharing, one of six, one of three, one of two, and full sharing. This approximation predicts asymmetry from the ions with no preferred component name. Gaussian integration of m identical modes gives a further entropy cost mRT/2 [ln q − Σ x_i ln k_i] after pure subtraction. Its sign is fixed by concavity of ln. All chemical potentials include the derivative through q.

Let f_i=1/D_i². For z unit vectors with sum zero, independently assigning cations with probability x gives E|Σ f_i u_i|²=z Var_x(f). Hence in the zero-order ensemble the induction gain per unlike pair divided by x_i x_j is B_ij=z E_h α_X (f_i−f_j)²/2. This is an average over a symmetric unperturbed geometry. The stiffness mode represents the cost of compatibility, while the field is calculated at the species-specific distances. A strictly common distance for all charges would remove that field. The equations are a superposition of two projected modes, not the exact relaxation of one set of atomic coordinates.

For mutual response retain the central anion and dipoles induced in its neighbors, discarding interactions between the neighbors. In atomic units their quadratic energy is

    p²/(2α_X) − p⋅E + Σ_j [q_j²/(2α_j) − q_j⋅T_j p] ,
    T_j=(3 u_j u_jᵀ−I)/D_j³.

Eliminating q_j subtracts Σ_j α_j T_j² from the inverse polarizability tensor. Replacing the tensor by a third of its trace yields the correction 2α_j/D_j⁶ per neighbor. Represent a local environment by equal numbers of i and j, so B is divided by 1−(β_i+β_j)/2 with β_i=2 z α_X α_i/D_i⁶. The denominators must be positive. We borrow the cation data from fluoride melts for both halides to isolate this hypothesis. The model concerns a change in the internal field, ignores short-range damping and gives no fitted net ionic charge or prediction of optical excess. The positive feedback is compatible with a negative optical excess if confinement reduces the underlying polarizability on mixing. No optical coefficient enters the regression.

### Differential audit

Write W for the coefficient matrix entering the graph, with K=exp[−W/(dRT)]. When elastic work is paid on the same contacts W=A−B. When paid separately W=−B and add ½ xᵀAx. Any independent matrix added this way uses x xᵀ in place of M. Let J=diag(x)+M and U=I+[(M∘W_q)1]kᵀ/(dRT), with ∘ the entrywise product. For W depending on q, add (k−q1) times ½ Σ M W_q to the potentials in the first derivation. The constrained allocation contributes to the Hessian as

    RT(1−d) diag(1/x) + dRT UᵀJ⁻¹U + ½ kkᵀ Σ M [W_qq−W_q²/(dRT)].

To see this, differentiate M1=x, so J d ln b=U dx. When both derivatives act on W use its partial second derivative and the explicit derivative of K. For random allocation the result is RT diag(1/x)+W+(W_q x)kᵀ+k(W_q x)ᵀ + kkᵀ xᵀW_qq x/2. Only the ideal entropy of composition is counted once. The log-stiffness term further contributes −mRT kkᵀ/(2q²). Project every matrix on the ideal-metric tangent basis. At fixed composition the heat is unaffected by the derivative in q. [The tests](test36.py) check finite differences of all three independent responses, including the four-cation case. Mechanical stability and absolute pure capacities outside their tabulated regions are separate questions.
## Internal orientation and energy variance

Let b^n be the odds against one cooperative alignment of n contacts at infinite T, q₀=1/(1+b^n), h=nE/z and m=z/n. E is a hypothesis for the full cage energy splitting using A_local or B. The new term is added to the symmetric unlike matrix in a mean disordered environment, contributing Σ_{i<j} x_i x_j F_ij. This counts an effective number of available rearrangements, not stoichiometric clusters. Define

    p=[1+b^n exp(−h/RT)]⁻¹,
    F=m{q₀ h−RT ln[1−q₀+q₀ exp(h/RT)]},
    H=m h(q₀−p),       C=m h² p(1−p)/(RT²).

F and H vanish as T tends to infinity. Centering removes the prior mean of the two-state perturbation, so the mean-field energy is unchanged in this limit. F≤0 by Jensen's inequality. The correction to entropy is −mR times the relative entropy of the posterior Bernoulli distribution against its prior. This entropy is relative to pure internal states. It is not deducted from the combinatorial entropy of cation assignments. The effective internal states may couple to composition in ways beyond the current x_i x_j availability. No inference that a real shell has been counted exactly is implied. The composition derivatives of the weights are essential in the potentials and curvature.

For b>1 the midpoint temperature satisfies T_half=E/(z R ln b). The integer n changes the sharpness without moving the midpoint. In particular the two-choice six-link strain model puts the half point for LiF–CsF at approximately 1940 K, so it predicts near-complete alignment at the calorimetry temperature, little remaining variance and a severely excessive attraction. This is the failure that motivates descriptor constraints on b.
## Thermodynamic exclusion using the direction of the chloride branch

The 1987 LiCl–CsCl compound identity is disputed. Allow an arbitrary number of compounds, polymorphs, and solid solution compositions with LiCl fraction y≥c. Allow arbitrary Gibbs functions for these phases. For y<c allow either pure CsCl, or a substitutional solid with Gibbs energy at least the ideal solid mixture based on both stable pure solids. Allow pure LiCl in every case. There is no restriction on the temperature law of the compounds.

At fixed T the derivative with respect to liquid LiCl fraction x of the driving energy to precipitate any fixed y is (y−x)g″(x). If the homogeneous liquid is stable from x₁ to x₂ with x₁<x₂<c, a high-y solid saturated at x₁ must be supersaturated at x₂ at the same temperature. Thus if this explains the first witness the highest liquidus at x₂ must be at least as high. A decreasing branch requires a low-y competitor. This argument avoids assuming monotonicity of all reaction heats.

For the selected curve law in [gates36.py](gates36.py), x is the LiCl fraction. On this binary d=0 with no log-stiffness term. Write g^E=x(1−x)[p+J/q+F(T)] with constant p, J>0, q=k₁x+k₂(1−x), k₁>k₂. The homogeneous curvature is RT/[x(1−x)]−2[p+J k₁k₂/q³+F]. F≤0. The partial mixing enthalpies are (1−x)²[p+J k₂/q²+H(T)] and x²[p+J k₁/q²+H(T)]. H(T) increases with temperature. Consequently [solid_shape36.py](solid_shape36.py) checks a lower curvature bound over the entire connecting rectangle for any tested pair. On the first-marker interval each fusion-plus-mixing partial enthalpy is positive from 730 to 960 K. Both D_i/(RT) then decrease in T. Composition monotonicity of each individual potential follows from curvature. The driver of any low-y phase is bounded above by the larger pure driver or, in the ideal envelope test, by RT ln Σ exp[D_i/(RT)]. For the two solubility caps maximize the ideal expression only on the allowed interval. On each of 16 x subintervals maximize the two potentials separately at opposite ends. Use the highest temperature U where that upper envelope could still precipitate, padded upwards by a microkelvin and floored at 730 K.

Write a_i for the lower edge of an allowed marker-temperature interval and b_i for its upper edge. If the absolute vertical error beyond each band were smaller than

    min(960−b₁, a₁−U, (a₁−b₂)/2),

then the predicted liquidus at x₁ must exceed U, lie in the verified rectangle, and exceed the predicted value at x₂. The low-y class fails the first test and the high-y class fails the last, a contradiction. Compositions may vary independently in their graphical intervals. For c=⅓, x₁≈0.2528 and x₂≈0.328, the second upper composition is 0.3328<⅓. With ±3 px in both directions, U≤791.41 K and the maximum residual beyond the permitted bands is at least 20.40 K. The same two witnesses work for c=0.40. See the [witnesses](results/shape_witness.csv). A particularly stable low-y solid or a changed liquid model can evade this statement. In [stoichiometry_scores.csv](results/stoichiometry_scores.csv) changing the stoichiometry alone, or rebuilding the historical fusion relation at a new stoichiometry, is a numerical sensitivity. It does not supply measured free energies of alternative solids.
## Continuous stability certificate for the finalists

The all-composition certificate is restricted to the random-contact limit with no log-stiffness penalty, a common η across edges, fixed descriptors, and the smooth or hard orientation law. It covers all lower-dimensional faces by continuity of the finite terms and restriction of the ideal metric to the active face. For either halide write

    g = RT Σ x_i ln x_i + ½ xᵀ W(T)x + η/2 min_r Σ x_i k_i (D_i−r)² ,
    W=(1−η) A_local − B + F(T).

Here r=(x⋅kD)/q, q=x⋅k. For any tangent vector v with Σ v=0 and u_i=k_i(D_i−r), the curvature is

    g″[v,v]/(RT) = Σ v_i²/x_i + β[vᵀ Wv − η(v⋅u)²/q],   β=1/(RT).

This reduces the challenging dependence on x to bounds involving a scalar r. It follows either by implicit differentiation or the Schur complement of the radial minimization. The sign of the coherent curvature term is negative. The response contributes no negative excess heat because it is a composition-weighted sum of nonnegative variances plus a linear entropy term. Curvature is a separate constraint.

1. For each temperature interval, each entry βW is concave in β. The second derivative is −RT² times the entry's heat capacity. Endpoints give a lower bound and the midpoint tangent gives an upper bound, including all energy and entropy pieces. For a sign partition of the components of v, take lower bounds on same-sign pairs and upper bounds on opposite-sign pairs. This produces one quadratic lower bound valid everywhere in that cone. No assumption of a positive-definite coefficient matrix is needed.
2. Split the range of r if needed. With a_i=x_i k_i/q the constraints are Σa=1, ΣaD=r, a≥0. The largest possible 1/q=Σ a_i/k_i is bounded by 1/min k or by the maximum over pure points and two-point interpolations to the ends of the allowed interval. This is a linear program with at most two nonzero entries at each vertex. The square (v⋅u)² is convex in r. Bounding its maximum by its values at the two ends and taking the larger β gives two quadratic forms to test.
3. A trial weight vector w with w_i≥0 and Σ x_i w_i²≤1 implies Σ v_i²/x_i≥(Σ |v_i|w_i)² by Cauchy–Schwarz. Unit weights suffice in many boxes. If r≥r₀ take f_i=−k_i(D_i−r₀), with x⋅f≤0. For r≤r₁ take f_i=k_i(D_i−r₁). For min f<0, w_i=√(1−a f_i/min f) with 0<a<1 obeys the inequality. These numbers only control numerical tightness of a proof. They are not model parameters.
4. Every tangent in a sign cone is a nonnegative combination of e_i−e_j from the positive to the negative group. Transport the positive mass to cover the negative mass. For the matrix V of such rows and nonnegative weights λ, v=Vᵀλ. Sign supports are disjoint, so |v|=|V|ᵀλ. To certify a relative lower bound ρ, add (1−ρ)(|V|w)(|V|w)ᵀ to the bounded excess matrix on these rows. A strictly positive entrywise result is sufficient. Otherwise subdivide a negative off-diagonal edge at the midpoint. The two resulting simplices cover the simplex of normalized λ. Rechecking on each simplex gives a sufficient condition even if the original entry signs differ.
5. [certificate36.py](certificate36.py) uses seven sign partitions, 25 K subintervals and numerical margins. A failed sufficient test is inconclusive. The output records the first successful ρ in descending order. These are analytic enclosures computed with double precision and positive margins, not a formal machine-rounded proof. The result pertains to homogeneous liquid composition stability, including possible metastable continuations. It cannot establish the absence of additional solid phases, the adequacy of the energy scales, or the realism of equilibrium extrapolations at the cold end.
## Reproducing the smooth curve winner S

The name in the tables is shared_mutual_fusion_12x12_work_mobile. Use z=6, η=1/z, d=0 and m=0 Gaussian modes. Take B with cation feedback. Use A=A_local and P=z⁻¹ B_bare. Define T* and H* by separately averaging the two JANAF melting temperatures and heats of fusion. The dimensionless weights are functions of measured pure inputs and descriptor values only. Define σ(y)=y¹²/(1+y¹²), M=σ(A/H*), V=σ(P/RT*), L=σ(max(B−A,0)/RT*). In the notation of the orientation derivation, evaluate all three F terms with E=A. Then

    w₀=(1−V)(1−M)+VL,    w₁=(1−V)M,    w₂=V(1−L),
    χ=−V ln[ L/z + 2(1−L) ],
    F_S = w₀ F(1,2) + w₁ F(z,2) + w₂ F(z,z−1) + RT χ ,
    g^mix= RT Σ x_i ln x_i + Σ_{i<j} x_i x_j [A_ij(x)−B_ij+F_S,ij(T)].

In the last line only A(x) uses the coherent fraction. Derivatives of A(x) enter the chemical potentials. Each edge tends to zero contribution to g when either species is absent. Neither a composition threshold nor an instantaneous temperature switch enters the features. The three weights form a convex combination. This averages free energies over fixed populations of environments. The separate log of a mean in χ assumes two internally interconverting orientation classes with degeneracies relative to the pure states of 1/z or 2. Averaging their logs instead gives the frozen variant. These are hypotheses, and averaging F and χ differently amounts to assuming two distinct processes. Their degeneracies, sigmoid exponent, energy scale and sharing rule are discrete model choices. The model does not measure a coordination number or demonstrate alignment. The partition correction is centered in energy, while RTχ intentionally permits a high-temperature entropy offset. It adds no H or Cp at fixed composition. Any nonzero explicit high-temperature entropy is an approximation over a finite window.

The order-zero liquid retains global thermodynamic derivatives and common-shell relaxation. The explicit pair allocation is random. Preferential occupation describes the internal states conditioned on an unlike environment, with no measured excess number of unlike neighbors. None of these results identifies a stoichiometric molecular species. The selected expression uses no continuously adjusted liquid coefficients. The molecular constants, imported pure functions and composition-specific solid thermodynamics are external inputs. The search over many discrete structures is real model flexibility even though none of its adjustable liquid coefficients are continuous.

The [band checks](results/certificate_bands.csv) use 10 K subintervals within each of four bands. The coarser [overall check](results/certificates.csv) uses 25 K. The certificate concerns a fixed set of descriptors.

## Phase boundary checks

Write D=y⋅μ_g−g_s for a tangent-plane driving energy, with the appropriate pure-liquid standard functions included on the solid side. The first solid on cooling maximizes D. With a unique active solid, the envelope theorem gives ∂D/∂x=(y−x) g″ in a binary, y and x measured on the same axis. At the liquidus dT/dx=(y−x) g″/(−∂D/∂T). The denominator is the difference between the partial molar liquid entropies weighted by the emerging phase and its molar entropy. It need not equal the entropy of melting at the bulk composition. A convex liquid and positive denominator require a sign change in y−x at a minimum, either continuously or by switching solids. Two cusps with a smooth maximum at the compound composition signal congruent melting. Switching solids with the same direction of slope can represent an incongruent reaction. Evaluating only the lowest temperature can miss this distinction.

[shape36.py](shape36.py) uses 1,001 x values in each binary including pure endpoints. It refines sign changes by local minimization and detects a change of phase identity or a jump in solid composition exceeding 0.15 per interval. The table gives local one-sided T derivatives using 0.002 K. It also counts driving-force sign changes on a separate grid of 250 compositions and 47 temperatures from 400 through 1550 K. Finite sweeps cannot exclude unobserved pairs of crossings in a single interval. Narrow congruent or incongruent boundaries depend on the assumed solid functions. A peak temperature residual at the reported composition and a minimum-temperature residual answer distinct questions. The 12 reported points include approximate minima with uncertain labels or positions, so neither statistic should replace the other.

## Extrapolating the binary assessment

For each pair write the historical excess as x_i x_j L_ij(u,T), with u the fraction of the species used as independent variable in the original bracket. To construct two **new** benchmarks, use u=x_i/(x_i+x_j) for Kohler or u=(1+x_i−x_j)/2 for symmetric Muggianu and sum the terms. The code differentiates every u and applies μ⁽ᴱ⁾=g⁽ᴱ⁾+∇g⁽ᴱ⁾−x⋅∇g⁽ᴱ⁾, with the scalar terms broadcast. These constructions reduce exactly to the SP liquid expressions on each binary. They are separate extrapolations of assessed data. There is no appeal to independently assessed ternary parameters. Solid solution extensions on edges of the solid diagram still restrict solid compositions. For example, a third cation cannot enter a binary solution. This is an important model error in interpreting the results.

The CsF check concerns an individual activity. For ideal vapor and pure-liquid CsF at unit activity, define p°_k = 10⁵ exp[(k g°_l−g°_gas,k)/RT] Pa for gas containing k CsF units. Use p=p°₁ a + n p°₂ a², a=x_Cs exp(μ⁽ᴱ⁾_Cs/RT). Setting n=2 counts cesium, n=1 counts gas molecules, and n=0 drops the dimer. Mixed gaseous species and nonideal corrections are outside this sensitivity. The pressure and its stated width define an interval in μ⁽ᴱ⁾ conditional on this speciation and pure reference. A contribution from additional Cs-bearing vapor species at the same activity would raise, rather than lower, the predicted Cs-bearing pressure.
## A ternary coefficient that cannot help enough

Fix the binary-derived homogeneous Gibbs function g₀ including all ideal and pure terms. For LiCl, KCl and CsCl in that order, let x be a strictly positive composition. A conventional cubic addition L(T) Π x_j vanishes on all binary faces. Its correction to chemical potential i is L(T) z_i, with z_i=(Π x_j)(1/x_i−2). This follows by differentiation of total G with respect to the molar amount at fixed other amounts. At x=(.555,.195,.250), z_Li<0 and z_K>0. Let d_i=μ₀,i−g_i^solid be the driving force against pure i. If the liquid is stable then

    L(T) ≥ −d_Li / z_Li ,    L(T) ≤ −d_K / z_K .

The coefficient is eliminated by w=z_K/(z_K−z_Li). The maximum of the corrected drives is bounded below by w d_Li+(1−w)d_K. A positive value at even **one** temperature rules out a homogeneous equilibrium liquid there. Consequently the upper liquidus, above which the bulk material remains entirely liquid, cannot lie below that temperature. No monotonicity in T of L is required. Additional solid phases may only tighten this particular inequality. Solid thermodynamic data remain conditional inputs. Altering g₀ or changing the composition may change the result.

For S using the primary pure standards, LiCl and KCl alone demand at least +192.8 kJ/mol and at most +8.36 kJ/mol respectively for the bracket at 536.15 K. The weighted lower bound is 930 J/mol. [cubic.csv](results/cubic.csv) records strictly positive values at rounded witness temperatures, including 583.24 K for S. A 47.09 K gap survives **any** single cubic with an amplitude depending only on T. No fitted L is involved. The tabulation also uses an alternate JANAF construction with or without ΔCp and two symmetric extrapolations of SP. [Composition variations](results/cubic_positions.csv) are a finite grid, not measured composition widths. Competing-solid choices cannot invalidate a witness based only on pure LiCl and KCl, unless those references are revised.

For an arbitrary differentiable face-preserving term g₃=F(x,T) Π x_i<0 at this composition, define D_i f=∇f⋅(e_i−x). The chemical-potential correction is g₃[1/x_i−2+D_i ln|F|]. Lowering the Li potential requires D_Li ln|F|>0.198. To remove a positive d_Li the right-hand side must be increased by d_Li/|g₃|. A single extra factor x_Li supplies 1/x_Li−1=0.802. A mean-field stiffness multiplier x⋅k gives only k_Li/(x⋅k)−1=0.176 at the central chloride inputs. This explains why merely rescaling a cubic is a poor route, and why the identity of the repeated contact matters.
## What a reported invariant can tell us

At fixed pressure, an invariant with n salts and one liquid can generally involve n solid phases. A minimum with fewer solid phases can occur at a special composition. Consider a proposed set of n solids. Use the same pure-liquid references for both sides. At temperature T, solve

    max_y [y⋅m−g_s(y,T)] = 0

for each such solid s, using only the solid free energies relative to pure liquids. The solution m is the chemical potential vector that any equilibrium liquid **would have to attain**. A candidate requires that every other solid has nonpositive maximal drive. If the n×n matrix of rows y is nonsingular the lever coefficients solve Yᵀf=x. Strictly positive entries support a eutectic-type reaction. Negative entries require moving at least one solid to the reactant side. For the latter we report the generic classification peritectic. These checks involve tangent contact and stoichiometry. The direction with temperature should also be checked at a claimed melting point. No claim of a unique global diagram follows from solving a finite list of proposed reactions. For the two special chloride troughs we look separately for two coexisting solutions with x between their compositions. Failure of this local solve does not establish nonexistence.

For a liquid baseline μ₀ and a proposed x,T define δ=m−μ₀. The required correction in molar free energy is exactly Δg=x⋅δ. The remaining n−1 differences are composition derivatives, e.g. ∂Δg/∂x₁ at fixed x₂ and displacing x₃ equals δ₁−δ₃. This separates a small integral change from large changes to slopes.

**Degree restriction.** Suppose a sum of changes comes from fixed-size independently sampled contact environments. For a ternary write it as Σ c_k(T) Π x_i^k_i, k_i≥1, with all coefficients of the same sign and degrees at most D. All binary free energies are preserved. A lower-degree term can be raised to degree D by multiplying by a suitable power of Σx, preserving its sign. At fixed x,T, divide the terms by Δg≠0. The resulting weights are nonnegative and sum to one. From extensivity,

    δ_i/Δg = ⟨k_i⟩/x_i − (D−1) ≥ 1/x_i − (D−1),
    D ≥ max_i [1+1/x_i−δ_i/Δg] .

The sum of the inferred counts is exactly D. The inequality is local and necessary. It permits any number of monomials or any T dependence of their coefficients. It is a bound on contact count **only** for this probability representation. It says nothing about the literal number of physical neighbors. It permits signed cancellations to evade the bound. It also places no restriction on rational site fractions or equilibrium populations inferred from a partition function.

[degree.csv](results/degree.csv) records δ and the bound. In the chloride ternary, the selected liquid requires δ≈(−1034,+590,+920) J/mol for the L, KC, LC assemblage and the reported event. The required Δg is only −229 J/mol. The bound is slightly greater than nine, so any one-sign correction through degree nine fails this exact local contact. This integer is sensitive to the references and measurement location. It falls to eight when the event is shifted down by 5 K. The [position changes](results/degree_grid.csv) evaluate additional finite differences, not uncertainties. In particular, when Δg approaches zero the ratio is ill-conditioned. A large degree in these tables is evidence of the difficulty of matching both energy and slope with the assumed baseline. It should never be used to infer a large physical cluster. The cubic witness above is stronger for predicting liquidus error because it requires no particular set of coexisting phases.
## The Li–Rb switch test

At the measured Li fraction x in a binary with pure solids and one equimolar line compound, let G(T)=gᴱ(1/2,T). For any temperature-only symmetric bracket on the current elastic reference, the excess at general x is

    gᴱ(x,T)=4 x(1−x)G(T)+η[C(x)−Ax(1−x)],   C=min_r ½ Σ x_i k_i (D_i−r)².

C−Ax(1−x) vanishes at x=1/2. The partial potentials of C are k_i(D_i−r)²/2. With y the Li fraction in a candidate solid and d_y its drive at G=0, the coefficient of G in the drive is 4[y(1−x)²+(1−y)x²]>0. Liquidus contact means max_y D_y=0, hence

    G/T=min_y −d_y / {4T[y(1−x)²+(1−y)x²]} ,   y in {0,1/2,1}.

This uses the full liquidus envelope. No individual marker is assigned to a chosen phase. A broader set of possible solids or revised line compound changes this inversion. From Gibbs–Helmholtz, if two enclosures of G/T have distance g, some intermediate temperature requires |Hᴱ(1/2)|≥g/max|1/T₁−1/T₂|. If T values coincide, disjoint enclosures at those temperatures are impossible. In S, the sum of all three centered orientation enthalpies per x_i x_j lies in [−A,0]. Hence a conservative maximum of |Hᴱ(1/2)| is (|A−B|+A)/4. This bound holds under arbitrary reassignment of fixed nonnegative weights summing to one and changes in the entropy penalty proportional to T, provided the splitting of n contacts is nA/z. Varying the weights with instantaneous T introduces new enthalpy terms. The necessary lower bound still applies, while the upper bound must be revisited.

[rb_limits36.py](rb_limits36.py) encloses each box by ordinary interval operations. The pure fusion free energy divided by T decreases because its enthalpy is positive throughout each interval, checked by sign bounds on the polynomial. Linear and monotone terms use their endpoints. Products use all four corners. Divide the graphical x and T ranges into 12 and 8 subintervals, then take the union. For η∈[0,1] test 24 subintervals with the **same** η in both contacts. Roundoff is not directed. The margins below are much larger than floating-point errors. No qualitative assertion of a uniquely correct old diagram is implied.

For LiF–RbF the two symbols at x≈.600 and .252 in [the data](results/rb_required.csv) require at least 70.9 kJ/mol even if η can be any fixed fraction from zero to one. The bound uses ±3 pixels for the axes and marker locations. The same pair with an extra 5 K on each marker still gives 22.9 kJ/mol against a 13.94 kJ/mol ceiling. For η=1/6, the full set includes a two-point witness even at an additional 20 K (15.1 kJ/mol required). For LiCl–RbCl the primary η gives a 55.1 kJ/mol minimum with graphical ranges against 11.80 kJ/mol available, but the exclusion weakens when η is free. The tabulated stresses include additional x and T shifts. These are conditional model exclusions. The review specifically warns about the LiF-rich liquidus, discusses differences between historical measurements and questions the entropy asymmetry required by the assessed liquid. The old model's quoted uncertainty for its reconstruction is separate from the accuracy of raw symbols.
## Compatibility of two preferred radial displacements

Let V denote the dimensionless high-field trigger and L the locking propensity from the definition of S. Suppose two populations of unlike contacts require different displacements r₁ and r₂. Minimizing

    κ/2 [(1−V)(r−r₁)² + V(r−r₂)²]

over their shared radial coordinate r leaves κ V(1−V)(r₁−r₂)²/2. Under separate relaxation this quantity would be zero. Take κ equal to the series stiffness k_i k_j/(k_i+k_j) and count one effective ordered encounter, with unlike probability 2x_i x_j. Approximate the displacement difference by a fraction of D_i−D_j. Write q for the fraction of a further sample of n sites occupied by the cation which impedes accommodation. Under independent sampling from the bath with mole fraction u, E[q²]=u²+u(1−u)/n ≡ f_n(u). Using the squared mean gives f_∞=u². Averaging separate costs over the two hypotheses of which cation is limiting gives an energy

    Δg = Σ_{D_i<D_j} A_ij x_i x_j V_ij (1−V_ij)
                           × [(1−L_ij) f_n(x_i) + L_ij f_n(x_j)] .

For n=1 this is a cubic in mole fractions. For n=3 and ∞ the highest degree is four. All factors are known from S except the hypothesis about the extra sample. The blocking assumption is motivated by the opposite signs of the observed asymmetry. Assign a large, obstructing repeat to a strongly locked contact and the shorter repeat to the compensating regime. This assignment is a testable hypothesis. The harmonic identity alone cannot establish its sign or the number of modes. Alternative orientations, a symmetric average, and multiplication of both energies by the same scale are explicit controls. The equilibrium of a separate constrained coordinate is the motivation for adding this energy, while double counting radial work is a real risk. It is not implied by the two-state logarithm itself.

In the implementation n=0 means the infinite-sample limit. C1, C3 and C∞ use one, three and infinitely many such extra draws. Conventional atomic descriptors, mode count and dimensionless exponents remain fixed. At fixed x the correction is independent of T, leaving all heat capacities unchanged and changing H by exactly Δg. The shifted equilibrium composition and any resulting changes in an apparent phase-transition enthalpy are separate matters.

If B_ij holds the coefficient of x_j times p(x_i)=x_i f_n(x_i), then Δg=p⋅Bx and u=∇Δg=p′⊙(Bx)+Bᵀp. The partial correction is u+(Δg−x⋅u)1. The Hessian is

    diag[p″⊙(Bx)] + diag(p′) B + Bᵀ diag(p′) .

There are no discontinuities at equal concentrations or where individual energies cancel. Binary faces are inherited identically when species disappear. A missing component may still have a finite limiting **excess** potential.

## Stability of the five-cation compatibility model

Extend the previous sign-cone proof to Li, Na, K, Rb and Cs. The two halides remain separate. Use all 15 sign partitions up to reversal. The original excess matrix enclosure is unchanged. On any simplex of compositions with vertices X_i the weighted radius is a ratio of affine functions with strictly positive denominator, so its extremes are at vertices. Use the smallest vertex q for the bound on 1/q. The Hessian of the new cost is quadratic or lower order in x. Homogenize with Σx_i=1. For barycentric coordinates λ on this simplex the matrix is a convex combination with weights λ_i λ_j of the corresponding polarized forms H(X_i,X_j). Polarization replaces x_a x_b by (X_ia X_jb+X_ja X_ib)/2 and x_a by (X_ia+X_ja)/2. Every βH(X_i,X_j) can be tested at the two endpoint β values. Use either an entrywise enclosure on the appropriate sign cone or each full coefficient matrix separately. The auxiliary ideal weights w are used only if X_i⋅w²≤1 for every vertex. Bisect the simplex along an edge when the relaxed tests are insufficient. This subdivides composition space, in addition to the earlier subdivision of sign-cone weights. See [implementation](fullbound36.py) and [472 interval checks](results/full_certificate.csv). Raw positive double-precision margins are reported without claiming formal rounding control. The fixed 450–600, 600–750, 750–1500 K bands passed lower bounds of 0.15, 0.35 and 0.45 times ideal, respectively. No assumption that the low-temperature liquid is the equilibrium phase is needed.
## The 10 K target

For two nominally identical fixed compositions with temperatures a and b, any single-valued prediction has worst absolute error at least |a−b|/2 by the triangle inequality. Allowing widths u,v and scoring only distance to the reported intervals reduces this to max(0,|a−b|−u−v)/2. At 75 mol% CsF this gives 15.55 K and 12.80 K, respectively. These arithmetic limits hold at the nominal point. If the actual compositions differ by Δx, even after granting the widths the mean absolute slope has to exceed 5.6/|Δx| for both distances to be below 10 K. The [composition check](results/ten_mass.csv) uses Lipkina's masses and a separate illustrative Dixon weighing shift with no assumption of identical processing. At the weighed x(LiF)=0.24685 and nominal 0.25, the required slope is 1,775 K per unit fraction after widths, while C1 supplies a 1.99 K separation. Even at 0.25367 on the Dixon side C1 supplies 4.33 K. A vertical adjustment of that curve cannot change this difference. This weighing scenario is neither an exhaustive uncertainty budget nor proof about unknown true compositions.

A separate condition follows without bounding slope magnitude. At a fixed temperature and a fixed solid composition y, ∂D/∂x=(y−x)g″. If the interval between two measured x values contains no possible solid composition, then D for any candidate is monotone in the interval. If both ends can be homogeneous liquid, so can the interior with respect to these solids. The middle of three ordered observations cannot have a last-solid temperature higher than both ends under global liquid convexity with the given solids. For nominal NaF fractions .33300, .40027 and .40283 the discrepancy is 38.25 K, forcing a worst error ≥19.12 K on those graphical centers. See [triples](results/ten_turn.csv). This restriction depends on the assignment, composition ordering and absence of other solids. The two close markers can change order under reading shifts. It is a warning about the nominal target. The exact duplicate in the two tabulated CsF experiments is stronger evidence about unlike protocols.

## A necessary upper curvature and a lower curvature obstruction

Let X be a reported ternary and t its reported temperature plus 10 K. A liquidus error strictly below 10 K requires that a single liquid can persist against all solid competitors at t. For any test solid y of molar free energy h(y), y·μ(X)≤h(y). All functions include ideal mixing and use the same pure liquid subtraction. For a candidate retaining prescribed binary faces and with directional curvature along X to y at most M times ideal, integrate the second derivative of g along the line. The linearization remainder of the ideal term is the relative entropy. This gives the pair of inequalities

    g(y)−h(y) ≤ g(y)−y·μ(X) ≤ M RT Σ y_i ln(y_i/X_i).

When y is on a binary, the numerator of the lower bound on M uses only edge and solid values. Take the largest necessary M across a finite set, leaving the rest unconstrained. No tangent equality or stationary minimum is assumed. This extends the stationary composition diagnostic of Study 28. In LiF–KF–RbF at 723.15 K, y=(0,.585,.415) already requires M≥2.62 with the C1 edge. In NaF–KF–RbF at 904.15 K, y=(0,.065,.935) requires M≥1.96, compared with C1's integrated ratio 0.93. See [numerical bounds](results/dome.csv). Larger curvature by itself is allowed. Meeting all constraints with a low degree while retaining positive curvature is the difficult part.

**Positive weighted combinations.** Consider an arbitrary signed polynomial correction vanishing identically on each binary face, with unrestricted coefficients at this one temperature. Every such polynomial on the simplex can be written as Σ c_k x^k with k_i≥1, |k|=n, by divisibility by all three fractions and multiplying by powers of Σx. Its drive correction for a solid y is

    x^k [1−n+Σ k_i y_i/x_i].

At any chosen interior z and tangent v, the inequality from requiring liquid curvature at least α times ideal is

    −(1−α) RT Σ v_i²/z_i − vᵀ H_ex,base v
      + Σ c_k z^k [Σ k_i(v_i/z_i)²−(Σ k_i v_i/z_i)²] ≤ 0.

Any nonnegative weighted sum of the necessary drive and curvature inequalities for which every coefficient vanishes gives an upper bound of zero on the weighted constants. A positive constant contradicts that bound. The search in [dual36.py](dual36.py) optimizes **weights of inequalities only**, recovers exact rational weights by elimination, and normalizes the sum on the solid rows to one. Only finitely many directions are needed to disprove the continuous constraint. An inconclusive search does not imply feasibility. [checkdual36.py](checkdual36.py) independently verifies all powers through each degree by multiplying truncated polynomials, verifies the rational sums, and recomputes the drives and Hessians by differences of the scalar Gibbs energy. Its [98 replays](results/dual_replay.csv) check the calculation without solving an optimization problem. The weights and monomial cancellations are exact on the stated nominal rational points. The numerical energies use floating-point arithmetic.

The [witness at 904.15 K](results/dual_terms.csv) for NaF–KF–RbF, X=(.21,.05,.74), uses just the RbF pure solid and six curvature probes for n=5 and α=0 with the C1 parent. The initial RbF drive is +1,373.62 J/mol. The six curvature terms can absorb only 486.48 J/mol before their sum contradicts global convexity. The positive difference 887.14 J/mol excludes **all** such corrections through degree five even with arbitrary T dependence. Granting another 10 K for the reported width leaves 644.37 J/mol at 914.15 K. A bound of 0.35 times ideal also excludes degree six for that parent. The fifth-degree test also rejects the assessed binary extrapolation as a parent. This result needs the specified base, fixed binary faces, available pure solid, complete homogeneous stability and reported composition, not the assumed eutectic reaction. It does not exclude a new binary liquid, a miscibility gap, a nonpolynomial correction, an event reclassification or some other measured composition. In LiCl–KCl–CsCl the cubic fails from two solids alone with the C1 base. The other systems have separate tests in [dual.csv](results/dual.csv).
## Asymmetric contact entropy and composition dependence

For an ordered unlike pair with a third draw, the excess probability of two i and one j over the reverse event scales as x_i x_j(x_i−x_j). A harmonic coordinate of spring k has a configuration length proportional to 1/√k at fixed temperature. A ratio of such lengths has a temperature-independent logarithm. The J hypothesis uses the remaining mismatch in configuration space

    Δg_J / (RT) = Σ_{ij} x_i² x_j J_ij ,
    J_ij = M_ij (1−V_ij) [ln(k_i)−ln(k_j)]/2 .

Here M and V are the strain and field switches in S. The energy is symmetric under joint relabeling because J is antisymmetric. On a binary it vanishes at equal fractions, where its derivative can be substantial. Its sign is an assumption about states suppressed by repetition. The opposing sign, other switches and length or polarization scales are tested in [neighbor36.py](neighbor36.py). The other two selected hypotheses use −(2L−1)V in place of M(1−V) and the log spring length (S prefix), or log distance (D prefix). The symbol S **alone** denotes the original smooth parent. The Hessian is twice diag(Jx) + diag(x)J + Jᵀdiag(x), with the factor two applied to all three terms. There is no additional H or Cp at fixed fractions. The continuous test adds a signed affine matrix to the existing Hessian bounds.

## Chemical association in a common excess background

In [association36.py](association36.py) the rows of B are the compositions of the species in integer formula units. The first rows are the identity. For a cluster s, the standard change per mole of species is h_s−RT ln w_s, with w_s the multiplicity. Monomer values are zero and one. The Gibbs minimum is over nonnegative amounts b satisfying Bᵀb=x, with ideal species fractions y=b/z, z=Σb. Include the C1 excess at fixed analytical composition and replace the ideal formula entropy by the species sum. In excess potentials the additive correction is RT ln(y_i/x_i) for each monomer. With λ_i=ln y_i, stationarity implies

    ln y = Bλ + ln w − βh ,   β=1/(RT),
    1ᵀy=1 ,   z Bᵀ y=x .

A ternary containing one cluster type needs only a scalar balance. Higher dimensions use the simultaneous constraints. The minimum is unique for finite inputs on the positive face. The entropy has only a radial zero mode, excluded by the amount constraints. Full liquid stability after adding C1 excess is a separate issue.

At constant temperature with J=Bᵀ diag(y) B, v=J⁻¹x, differentiating both constraints gives

    ∂λ/∂x = [J⁻¹−vvᵀ/(x·v)]/z .

Subtract diag(1/x) before adding to the original dimensionless Hessian. At constant x the increment to H is z y·h. Put q=Bᵀ diag(y) h and ω=dλ/dβ. The balance gives

    ω = J⁻¹ q + v [z y·h − x·J⁻¹q] / (x·v),
    ΔCp = z Σ y_s (h_s−B_s ω)² / (RT²).

This follows from differentiating z y·h using y′=diag(y)(Bω−h) and differentiating conservation to eliminate z′. It also shows why two internal-state pictures may produce similar free energies yet respond differently to calorimetry. Assigning h from a fraction or difference of work terms already in C1 risks double counting. Such assignments test a relaxation hypothesis. They are not microscopic measurements of association energies.

### How many sites would a cluster require?

At a chosen liquid composition let d_i be the C1 drive for pure crystal i. If an equilibrium single liquid is to persist, y_i≤r_i=x_i exp(−d_i/RT). Let I contain one or two of three components, f=Σ_{i∈I} r_i, and x_I their feed fraction. Each cluster must contain every component to leave all binary faces unchanged under this ideal mixture convention. A cluster has n_s total and n_Is selected units, with n_s≤m. The amount z per unit feed is 1−Σ_s(n_s−1)b_s, where s now ranges over clusters. Using the cap on the monomer sum,

    x_I−f ≤ Σ_s b_s [n_Is−(n_s−1) f]
          ≤ min_{j outside I} x_j × max(0, m(1−f)−(3−|I|)+f)

when x_I>f. For NaF–KF–RbF at 904.15 K take I={Na,Rb}. Even allowing all the available K to associate gives m≥11.781. The best bound switches to I={Rb} at 914.15 K, still requiring at least ten units. See [budget_sizes](results/budget_sizes.csv). This restriction concerns simultaneous depletion of free species. It does not identify a physical 12-ion cluster.

### Strength of association even with unbounded sizes

Write p=x_K and A=1−r_N−r_R. The regular K–Rb solution has a penalty Ω u(1−u)≤Ω u where u is its K fraction. Replacing the penalty by the linear upper bound makes precipitation harder. The relaxed maximum drive is RT ln(y_R/r_R + e^(−βΩ) y_K/r_K). Thus y_R+λy_K≤r_R with λ=r_R e^(−βΩ)/r_K. For the pure-only test set λ=0. Now

    A ≤ (1−λ)y_K + Σ_s y_s ,
    p[1+Σ_s(n_s−1)y_s] = y_K + Σ_s k_s y_s ,
    (A/p + λ − 1)y_K ≤ Σ_s [1+A(n_s−1)−Ak_s/p] y_s .

For each stoichiometry (i,k,j) in Na, K, Rb order, sum all association constants including multiplicities. Bound those sums above by Kmax. Divide the last inequality by y_K>0. Its right side is bounded by Kmax times the sum of the positive parts of the bracket multiplied by r_N^i r_K^(k−1) r_R^j. The sum through n=180 uses a finite geometric series for each i+j. The rest is bounded by Σ n³ max(r)^(n−1) for n>180. This gives a lower bound on Kmax, independent of how many shapes share each composition. For C1 at 904.15 K it is 1035.15, corresponding to a magnitude of 52.19 kJ per mole of associated species inclusive of the entropy of degeneracy. Small shifts in reported composition can change this number considerably. [budget36.py](budget36.py) reports the sensitivity. A large cluster could be a collective ordering fluctuation. This calculation cannot establish or disprove its existence.

## A partition function for overlapping neighborhoods

Consider an effective neighborhood with a Poisson number of samples, mean n. Independent marking from a bath of composition x gives independent counts N_i of mean n x_i. The probability of at least one i is p_i=1−exp(−n x_i). An additional state involving i,j,k is accessible only if all three occur. A normalized ground state and mutually exclusive excited configurations give a probability-weighted relative state count

    Z = 1 + Σ_{i<j<k} w_ijk p_i p_j p_k ,
    g_V = −RT ln Z / m ,
    w_ijk = b exp[−6 min_{r<s in triplet} A_rs/(R T*rs)] .

Use the local elastic A and mean pair melting temperature T* in the ratio. V1 takes (n,b,m)=(12,1,2). V12 takes (12,6,6). Both use a mean of twelve samples. The names are shorthand for two catalog members. The 6 in the exponent represents one shell of repeated interchange work. The evaluated weight is temperature independent. It expresses an effective count of accessible states, with the pair melting scale used to rank environments. Treating the exponent as an actual Boltzmann factor at T would change the H and Cp predictions. The denominator m counts formula units per statistically independent opportunity. Poisson thinning and combining probabilities **inside** the log are annealed, mean-field assumptions. A frozen local environment would require averaging logs. Overlap here permits a rare ion to affect several neighboring units. It avoids consuming the ion in a discrete chemical entity. Bulk analytical fractions and charge neutrality are conserved.

For f=g_V/(RT), let L=∇Z/Z with derivatives in x. Then

    μ^V/(RT) = f1 − (L−(x·L)1)/m ,
    H_f = [LLᵀ−∇²Z/Z]/m .

The potential increment lies on the same Gibbs surface as all other properties. Every binary and pure face retains its original active-species properties. Even a dilute third component can have a nonzero limiting excess potential. The kernels extend continuously through a vanishing fraction. The implementation evaluates an active face with its zero components removed. The saturated term leaves H and Cp unchanged at a given x. Consequently, these observables cannot distinguish V1, V12 and C1 at a fixed composition.

### Verifying stability on the continuous domain

[enclose36.py](enclose36.py) passes a reciprocal temperature interval and coefficient matrices to [curvature36.cpp](curvature36.cpp). In every axis-aligned box intersecting the simplex let x⁻≤x≤x⁺, tightened by Σx=1. Use the temperature bounds of the earlier certificate, 0.90/x⁺_i for each ideal diagonal entry, and interval bounds for the affine C1 and optional neighbor Hessians. For the coherent rank-one correction use the smallest possible k·x. The extremal values of r=x·(kD)/(x·k) follow by filling spare mass in increasing or decreasing order of D. This works here since k_i(D_i−r) increases with i for all r between the extreme radii, checked at both endpoints of that affine inequality. For a fixed direction the negative square is concave in r, hence the minimum occurs at an endpoint.

The diagonals contributed by the volume are L_i(n+L_i)/m. Write Z=U+p_i V where U,V have nonnegative coefficients in the remaining p. Since V/(U+p_i V) increases with V, a lower bound on L_i is n exp(−n x⁺_i) V⁻/(U⁺+p⁺_i V⁻). For a pair write Z=a+b p_i+c p_j+d p_i p_j with all coefficients monotone in the other p. Then

    H_f,ij = n² exp[−n(x_i+x_j)] (bc−ad) / (m Z²).

The code encloses each factor with sign-aware interval products. For each of the 15 nonconstant sign choices up to reversal select lower entries for same-sign products and upper entries otherwise. Project onto the basis e_i−e_5. Cholesky pivots above 10⁻⁶ suffice for positivity. Subdivide unresolved boxes. Summing both anions and six temperature bands, [V12 took 2,717,120 visits and V1 took 924,254](results/volume_certificate.csv). The checks include ideal divergence near boundaries and extend by restriction to tangent directions of all lower-dimensional faces. This establishes a numerical lower enclosure of 0.10 times ideal for the nominal inputs over 450–1500 K. The implementation uses double precision with a pivot margin. It lacks directed rounding, and gives no guarantee about uncertain descriptors, mixed anions, other phases or conditions outside the interval.

The J, S and D prefixes add the corresponding fixed neighbor entropy. All six combinations with V1 and V12 passed the same continuous test. The V18-style lower peak on the original grid came from interchange_18_1_2. Its directly differenced [negative curvature](results/final_caution.csv) near a dilute chloride mixture invalidates it, even though it passes every original grid test.

## A fourth ion, negative and positive work

For four distinct cations ordered by radius let u be the fraction of the largest. Multiply the ordered-neighborhood probability Πx_i by a contrast energy between shortest and longest contacts. A competing stabilization or incompatibility of equal absolute magnitude has mean sign 1−2(1−u)^n if the penalty occurs after at least one repeated large ion in n draws. The control with n=0 in the code has sign +1. For more than four cations sum over all such subsets. Composition derivatives include both probability and sign. The term is T independent. [fourth36.py](fourth36.py) checks 210 hypotheses with no continuous parameters. Its stability screen is sampled only. The three feed comparison uses the S6 heating point, the INL upper intercept and the chloride quaternary. The four-observation peak includes S6 cooling. Each lower-event comparison is conditional on an identified four-solid assemblage.

A constraint on **every** such correction follows without specifying a function. At temperature t let μ* be a supporting solid plane whose four touching compositions are rows of Y. If Y⁻ᵀ b and Y⁻ᵀ(b−0.01x) are nonnegative, replacing part of the all-solid feed b by one mole percent liquid at x costs exactly 0.01[g(x)−x·μ*]. The alternative is feasible. A negative cost precludes an all-solid equilibrium at t. Every everywhere-nonpositive increment preserves a negative witness. For INL, C1 fails at 641.75 K with x=(.438,.054,.202,.306). For the S6 663.3 K peak, V12 fails at 653.3 K with a liquid containing no Na and x(Li,K,Cs)=(.46,.23,.31). Hence even arbitrary signed quaternary increments that preserve all ternaries retain that failure **if** that peak marks first equilibrium melting. The latter gap is only 4.68 J/mol of trial liquid. Uncertainty of solid energetics or peak assignment could dominate it. See [the limits](results/fourth_face.csv).

## Liquidus gradients from two nearby assignments

At fixed composition A require the largest precipitation drive at t_a=T_A+10 to be nonpositive. At B require a drive at t_b=T_B−10>t_a to be positive. This assumes normal freezing and both targets are last-solid events. At A let s be a lower bound on the **secant** (D_branch(t_a)−D_branch(t_b))/(t_b−t_a) for every competing branch, where each branch is already maximized over its solid composition. At t_b fix the solid y giving the maximum at B. Then y·[μ(B)−μ(A)]≥s(t_b−t_a). Gibbs–Duhem makes its derivative along the segment equal to (y−x)ᵀ H_g (B−A). Suppose 0≤H_g≤M RT diag(1/x) on the tangent plane. In the ideal metric the centered operator H_g/(RT)−(M/2)I has norm at most M/2. With δ=B−A the derivative is bounded above by

    (M RT/2) [ ||y−x||_x ||δ||_x + Σ y_i δ_i / x_i ],
    ||u||²_x = Σ u_i²/x_i .

The maximum of this convex expression over y lies at a vertex e_i, for which the first norm is √(1/x_i−1). Bounding the segment by component intervals gives [the sensitivity table](results/gradient_limits.csv). For 10a, assuming only s=15 J/mol/K requires M≥2.716 at nominal coordinates. V12 has a minimum branch secant of 23.65 J/mol/K at A and maximum sampled relative curvature 1.021 along this segment, versus the necessary 4.283 for its secant. Reading uncertainty weakens the bound. No such lower limit on secants is imposed universally. The 6b example additionally assumes the S5 ratio and distinguishes a DSC symbol from another upper symbol.

## Why the two Rb assignments depend on the solid model

For LiF–KF–RbF suppose LiF, LiRbF₂ and a regular (K,Rb)F solid form the eutectic. Relative to the pure solids the Rb tangent is δ_R=2(−18811+14.093T)+Δg_fus,L+Δg_fus,R. For NaF–KF–RbF take NaF, a dilute (K,Na)F solid and the same regular (K,Rb)F. Na equilibrium fixes the dissolved Na fraction at exp[−24770/(RT)], below the imposed cap. The K tangent is δ_K=RT ln(1−exp[−24770/(RT)]). Both tangents decrease with T in the stated intervals, explicitly bounded in [coexist36.py](coexist36.py). For the mole fraction v of the fixed-potential species in the regular solid,

    δ = RT ln v + 2500 (1−v)² .

The right side increases with v for these temperatures and decreases with T. Use the most negative δ and lowest T to obtain a conservative lower bound on v. The other member of that solid has fraction ≤1−v and occurs in neither remaining solid. The regular phase itself cannot exceed 1−x_L or 1−x_N, respectively. At the nominal composition and ±10 K the upper bounds on bulk KF and RbF are .07701 and .03032, respectively, against .325 and .74. These are exclusions of the assumed three-solid eutectics, independent of the liquid law. The balanced solid feed can also reach a two-solid trough. An interior stationary point there requires the liquid composition in the segment joining the two solid compositions. The implemented root checks that segment, omitted drives and 24 nearby directions. A negative lever coefficient implies a different reaction. [Stationary points](results/coexist.csv) are explicitly local, and the search need not find all of them.

## Structural selection and what was adjusted

All temperature comparisons in the main ledger keep their nominal compositions fixed and use calculated minus observed sign. For a group g with n_g rows the balanced RMS is √mean_g(mean_i e_gi²). A system is an exact cation set and one halide. The worst error is max |e|, without a weight. A pass uses strict |e|<10 K. A reported interval is also tested separately with |e|≤u. An unreported width gets no added allowance. There are no estimates of population coverage from dependent diagram markers. Named liquidus rows comprise eleven Dixon S3–S6 upper events plus fifteen interior unstarred Kang upper measurements. Only 21 overlap the core 391. The supplementary 396 table adds the other five. The 428-row scenario diagnostic includes alternate interpretations and duplicate inputs. It must never be interpreted as independent replication.

There are zero continuously fitted liquid coefficients in V1, V12 and the J variants. For a conservative count, allow eight scalar choices to characterize the adopted expression, z, coherent fraction, switch power, blocking draw count, occupancy mean, state multiplicity, sharing denominator and exchange multiplier. Some are fixed or linked. One signed multiplier describes J. Topology, use of feedback, state patterns (one contact with two orientations and six contacts with either two or five), and descriptor definitions are discrete model choices. Searching many choices spends flexibility beyond this coefficient count. The fixed nominal radii, exponents, polarizabilities, melting inputs and solid parameters are documented separately. None is inferred by minimizing temperature residuals. The count is for the **liquid**. A complete phase database requires more inputs.

The retrospective comparisons first select the background, then choose among fixed extensions. For the volume and combination catalogs, ranking by peak breaks ties on misses then balanced RMS, ranking by balanced RMS breaks ties on peak then misses, and ranking by successes breaks ties on peak then balanced RMS. Every cation fold removes all rows containing that cation. Use the larger absolute held-out residual for rows tested in multiple folds, keeping its sign. These folds repeat the structural choice conditional on the available dictionary. Prior use of related observations to design it makes them stress tests. No external validation is claimed.
## What a symbolic ensemble can achieve

The numerical comparison of 12 models includes C1, V1 and V12, crossed with the four neighbor treatments (off, J, S and D). The 18-model set adds Study 35, SP, S, C3, C∞ and A3. All use one solid database. A convex combination of Gibbs energies with weights independent of composition at fixed temperature has partial potentials equal to the same combination of partial potentials. This includes weights selected from ion features. A discontinuity in the formulas at a composition boundary would require its own test of phase equilibrium and continuity. The comparison assumes a normal single last-solid crossing and a homogeneous liquid.

Define F(μ) as the maximum over all solid compositions y of y·μ − h(y) on the common pure-liquid reference. The y components are nonnegative and sum to one. For any point in the convex hull of the potentials,

    F(componentwise minimum of μ_j) ≤ F(Σ w_j μ_j) ≤ max_j F(μ_j).

The first inequality uses monotonicity, the second convexity of the maximum of affine functions. If even the right-hand side is negative at Tobs−10, the liquidus is too low. If the left-hand side is positive at Tobs+10, it is too high. [hull36.py](hull36.py) applies both tests, repeats them after enlarging the window by a known width, and gives an optimistic lower bound on absolute error for each entry. The low-side distance follows from the largest upper crossing of the individual parents. At the high side the code verifies a positive lower drive at a trial temperature just below the calculated limiting root. No such bound can certify a pass. The ensemble RMS floor is the square root of the mean of the squared pointwise lower bounds. It can be optimistic even if each lower bound is sharp because a single global choice may fail to attain the separate extrema.

For the extended test, pool the 18 reported entries, all 471 compatibility expressions that survived both initial screens, 375 screened neighbor variants, 140 screened overlap formulas and all 71 chemical association choices. This gives 1075 entries before removing duplicates, including formulas which might later fail other tests. Enlarging a dictionary weakens an impossibility result in the sense that it is harder to exclude the whole set. Repetitions have no effect on an extremum. These entries give an outer comparison class, never one fitted model.

A stronger bound uses an actual fixed crystal. At ID 524 take a (K,Rb)F solid with y=(0,u,1−u). The least drive over all liquid entries for this solid is the least value among convex mixtures as well. Search u in increments of 0.001 and retain the largest of these lower bounds. A finite grid suffices for this exclusion since any single admissible y suffices. At 904.15 K, u=.044 and Ω=2500 J/mol, every entry gives at least +862.67 J/mol. Even pure RbF gives at least +320.96 J/mol. At 914.15 K, which includes the extra reported 10 K allowance, the respective numbers are +617.98 and +71.14 J/mol. [hull_solid.csv](results/hull_solid.csv) also records doubled Ω and nine discrete feeds including the nominal composition. The 45 K lower bound at nominal input has little energy margin. The 30 K exclusion retains a positive margin in all 18 feed and Ω scenarios. These scenarios are sensitivities, with no claim about every intermediate composition.

### If the weights are functions of composition

Write g=Σ w_j(x) g_j(x) with nonnegative weights summing to one. Then the incremental drive beyond a simple average is Σ g_j D_(y−x) w_j. The directional derivatives sum to zero. With Δ the spread of the g_j at x, the magnitude of this increment cannot exceed (Δ/2) Σ |D_(y−x) w_j|. A positive lower drive d requires the sum of absolute directional weight changes to reach at least 2d/Δ. The direction here is the vector y−x, with one unit of step corresponding to replacing the liquid composition by the trial solid composition. The value 0.690 in [hull_solid.csv](results/hull_solid.csv) at 904.15 K is a necessary directional slope for the 1075-entry comparison, with no sufficiency claim.

One can also constrain a composition-dependent ensemble without knowing its gradients. Suppose the liquid lies between L=min_j g_j and U=max_j g_j everywhere at this temperature and has curvature at least α times ideal. For z=x+σh(e_i−x) in the open simplex, σ=±1, the supporting-plane inequality for g−αg_ideal implies

    σ μ_i ≤ (σ−1/h)L(x) + [U(z)−α RT Σ z_k ln(z_k/x_k)]/h .

Here σ−1/h≤0 for admissible positive steps on both rays. Minimize the right side over finite probes. Use σ=+1 at Tobs−10 and σ=−1 at Tobs+10 to bound the possible drives. These are individual necessary tests for the specified envelopes and fixed solids. They neither assume a form for the selector nor couple several observations. See [adaptive36.py](adaptive36.py). Under ordinary convexity the 12-model set cannot pass 33 binary readings across 11 systems. For the 18-model set, these particular inequalities are inconclusive. The duplicate source conflict remains even if no separate test fails. All calculations use floating point.

### A physically constrained adaptive selector

In [draw36.py](draw36.py), sample with normalized probability p_i = w_i x_i/(w·x) where w is constant, proportional to area D², field magnitude D⁻², stiffness k or compliance k⁻¹. The probability r of drawing the same type n times is Σ p_iⁿ. Blend two free energies as f=P+r(Q−P), where P and Q are C1, V1 or V12 divided by RT, omitting the common parent. Set b=w/(w·x), u_i=n b_i p_iⁿ⁻¹. The gradient of r is u−n r b. Its Hessian is

    diag[n(n−1)b_i² p_iⁿ⁻²] − n(ubᵀ+buᵀ) + n(n+1)r bbᵀ.

Along tangent directions the Hessian of f therefore contains the weighted parent Hessians, (Q−P) times the Hessian of r, and both cross terms in the gradient of r and that of Q−P. The last gradient may be replaced by the partial potential difference on the tangent plane. All model derivatives use the product rule. The result retains the binary limits, enthalpy and Cp of C1. Five biases, three draw counts (2, 3, 6) and six ordered choices yield 90 new rules plus the three controls. This includes a choice of draw count and a structural choice of sampling bias, with the same ion inputs. No continuous coefficients were inferred. Treat these as selection diagnostics. The recommended formula remains a single V12 branch. [draw_guard.csv](results/draw_guard.csv) covers 10387 states including previous dilute extrema and [draw_transfer.csv](results/draw_transfer.csv) repeats selection on the retained families. The continuous nominal convexity enclosure on the parents does not automatically extend to a composition-dependent blend.
