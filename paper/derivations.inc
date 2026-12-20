\clearpage
\begin{singlespace}
\footnotesize
\renewcommand{\arraystretch}{1.10}
\subsection{S1--S3. Fusion, saturation and integration of excess entropy}
\noindent The following definitions apply within the indicated derivations. For example, $h$ measures the width of a composition interval in S2, whereas $h(x)$ in the liquid model represents the reduced enthalpy of mixing.

\medskip
\begin{symboltable}
\entry{s,\ x_s}{Salt index and liquid mole fraction. For KCl, $s=0$ and $x_0=1-x$. For LiCl, $s=1$ and $x_1=x$.}
\entry{a_s,\ b_s,\ c_s,\ e_s,\ F_s}{Coefficients of $1,T,T^2,T\ln T,1/T$ in the fusion Gibbs energy in Eq.~(S1). Units in that order are J/mol, J/(mol K), J/(mol K$^2$), J/(mol K) and J K/mol. Here $\ln T$ means $\ln[T/(1\,{\rm K})]$. Elsewhere $\ln a_s$ refers to salt activity.}
\entry{D_s,\ d_s}{Reduced driving force $\Delta\mu_s/(RT)$ and its value with the excess entropy contribution removed, $D_s-A_s$.}
\entry{A_s,\ B_s}{Partial molar forms of $f$ and $h$ in S2 and S5. For salt $s$ these are $f+(s-x)f'$ and $h+(s-x)h'$, respectively.}
\entry{Q_0,\ Q_1}{Reduced partial excess entropies $A_0/x^2$ for KCl and $A_1/(1-x)^2$ for LiCl.}
\entry{x_a,\ x_b,\ x_c}{Three increasing LiCl mole fractions along the same liquidus branch. $T_a,T_b,T_c$ are the corresponding temperatures in K.}
\entry{\lambda,\ \epsilon}{Interpolation weight $(x_b-x_a)/(x_c-x_a)$ and temperature half-width in K for the three observations.}
\end{symboltable}

\subsection{S2. Moments over a composition interval}
\begin{symboltable}
\entry{k,\ h,\ z,\ t}{Entropy curvature $k=f''$, interval width $h$, intermediate composition $z$ in $[x,x+h]$ and relative position $t=(z-x)/h$.}
\entry{v(t),\ a(t)}{Curvature derivative $k'(x+ht)$ and its shifted, scaled form $a(t)=[v(t)+L]/2$ between 0 and $L$.}
\entry{A,\ B,\ C}{Zeroth, first and second moments of $a(t)$ over $0\le t\le1$. The moment of order $j$ is $\int_0^1 t^j a(t)\,dt$.}
\entry{m,\ w}{Center $B/A$ for $A>0$ and nonnegative auxiliary variable satisfying $Lw\ge A^2$ and $AC\ge B^2+w^2/12$.}
\entry{u,\ p,\ q}{Zeroth, first and second moments of $v(t)$ over the same interval.}
\entry{M,\ N}{Zeroth and first moments of $k(x+ht)$ with respect to $t$.}
\end{symboltable}

\subsection{S3. Bounds on saturation temperatures}
\begin{symboltable}
\entry{K_s(x,t),\ v(t)}{Weight multiplying $v(t)=k'(t)$ in the integral for $A_s(x)$. Here $t$ spans the full composition interval.}
\entry{i,\ j,\ x_i,\ T_i,\ s_i}{Indices of inequalities and the composition, temperature in K and crystal identity of inequality $i$. $d_i,A_i$ denote $d_s,A_s$ evaluated for this observation.}
\entry{\sigma_i,\ \lambda_i,\ w_i}{Sign ($+1$ or $-1$) orienting the inequality, nonnegative multiplier and signed weight $w_i=\sigma_i\lambda_i$.}
\entry{b_i,\ \beta_0,\ \beta_1,\ \beta_2}{Coefficient $-(x_i-s_i)^2/2$ of $k(0)$ and three Bernstein coefficients of the weighted sum of kernels on one interval.}
\end{symboltable}

\clearpage
\subsection{S4--S6. Temperatures, uncertainty and salt activities}
\begin{symboltable}
\entry{T_{\rm arrest},\ T_{\rm obs}}{Earlier thermal arrest in a mixture and observed melting temperature of a pure salt, K.}
\entry{\ell,\ u,\ r}{Lower and upper limits on the equilibrium liquidus temperature and error bound for comparison with a reading, $(u-\ell)/2+2\,{\rm K}$, all in K.}
\entry{e_j,\ \epsilon_j,\ N}{Calculated minus measured temperature and reported uncertainty half-width for observation $j$, in K, and number of observations in the comparison.}
\entry{\delta,\ B,\ U}{Maximum absolute composition error, bound on partial molar mixing enthalpy error in J/mol and reference temperature of 800~K. $H$ in $H/(RU)$ is the reference molar enthalpy of mixing.}
\entry{U,\ a,\ b}{In the eutectic calculation $U$ is the lowest upper limit on $T_{\rm E}$ in K from the earlier arrests. Compositions $a,b$ bracket $x_{\rm E}$.}
\entry{P,\ C_j,\ \lambda_j}{Property to be bounded, constraint $C_j\le0$ and nonnegative multiplier. Each $\lambda_j C_j$ has the units of $P$.}
\entry{c,\ d_i,\ K_f,\ K_h}{Constant, coefficient of a normalized reference shift and integral weights for $f^{(3)}$ and $h^{(3)}$ in the bound on $P$. All have the units of $P$.}
\entry{L_f,\ L_h}{Limits on the rates of change of $f''$ and $h''$ with composition.}
\entry{y,\ x^{\rm s},\ \Omega}{Minority mole fraction, LiCl mole fraction and regular solution interaction energy (J/mol) in the crystal. For a KCl-rich crystal $x^{\rm s}=y$. For a LiCl-rich crystal $x^{\rm s}=1-y$.}
\entry{D_{\rm major},\ D_{\rm minor}}{Values of $D_s$ relative to the pure crystals of the majority and minority components of the solid solution.}
\entry{a_{\rm KCl,1},\ a_{\rm KCl,2}}{Activities of KCl for the two liquid descriptions in Figure S2.}
\entry{V,\ F}{Cell potential in V and Faraday constant, $96485$~C/mol, used in the test of the voltage--activity relation.}
\end{symboltable}

\subsection{S5 and S7. Transfer enthalpies and common references}
\begin{symboltable}
\entry{x_j,\ H_j,\ Y_j}{Composition, reported mixing enthalpy and quotient $H_j/[x_j(1-x_j)]$ for mixture $j$. Both enthalpy quantities are in J/mol.}
\entry{a,\ b,\ c,\ \alpha,\ \lambda}{Ordered compositions in a three-point comparison. Both $\alpha$ and $\lambda$ denote the interpolation weight $(b-a)/(c-a)$ in their respective tests.}
\entry{T_{\rm start},\ T_{\rm end}}{Initial and final temperatures of a transfer in K. $C_p^{\rm s}$ and $C_p^\ell$ are the solid and liquid heat capacities in J/(mol K).}
\entry{\Delta H_{\rm start}}{Initial enthalpy relative to a mechanical mixture of pure crystals, J/mol.}
\entry{q_j,\ u_j,\ H_{j,\rm central}}{Mixture transfer, its half-width and central mixing enthalpy after subtraction of the pure transfers, J/mol.}
\entry{b_i,\ b_j,\ p_i}{Measurement biases of pure salt $i$ and mixture $j$, and signed displacement of a pure reference, J/mol. $p_{\rm K}$ and $p_{\rm Li}$ refer to KCl and LiCl.}
\entry{H,\ H_1,\ H_2}{In S7, $H=H^{\rm E}(0.582)$ and $H_1,H_2$ are its values for two liquids, J/mol.}
\entry{Q,\ \alpha,\ b_-,\ b_+}{Common dimensionless reference shift or log activity, its coefficient and limits on $H+\alpha Q$. The coefficient and limits are in J/mol. For two shifts $Q=(u,v)$ the correction is a sum of two terms.}
\entry{p}{Common multiplier of the event and calorimetric half-widths in S7.}
\end{symboltable}

\clearpage
\subsection{S7. Capsule corrections and excess heat capacity}
\begin{symboltable}
\entry{E_j,\ n_j,\ n_{\rm Ni},\ r_j}{Energy measured for drop $j$ in J, amounts of salt and nickel in mol, and capsule loading $r_j=n_{\rm Ni}/n_j$.}
\entry{q_{\rm Ni},\ \delta q_{\rm Ni}}{Nickel transfer enthalpy and common shift in its value, J/mol Ni. Subscripts $a,b,c$ on $r$ identify the three mixtures in order of increasing LiCl content.}
\entry{T_0,\ c}{Reference temperature of 1070.51~K and coefficient in $C_p^{\rm E}=cx(1-x)$, J/(mol K).}
\entry{Q(T),\ \delta g}{Temperature function $1-T_0/T-\ln(T/T_0)$ and corresponding change $C_p^{\rm E}Q(T)/R$ in reduced Gibbs energy.}
\end{symboltable}

\subsection{S8. Thermodynamic factor and KCl driving force}
\begin{symboltable}
\entry{p(x),\ d,\ B_d}{Log activity ratio $\ln(a_{\rm LiCl}/a_{\rm KCl})=g'$, composition increment and centered difference estimate of $\Gamma$ using $x-d$ and $x+d$.}
\entry{j,\ W_j}{Index and width of the driving force range in J/mol KCl. The two cases omit ($j=0$) or include ($j=1$) the five calorimetric transfers.}
\entry{W_{\rm in},\ W_{\rm out}}{Separation attained by two liquids and upper bound on the width, J/mol KCl. A final index 0 or 1 denotes the calorimetry choice.}
\entry{l_j,\ h_j,\ a_j,\ b_j}{Lower and upper limits of the enclosing interval and the two attainable driving forces, in increasing order within each pair, J/mol KCl.}
\entry{a_A,\ a_B,\ T_A,\ T_B}{KCl activities at the stated conditions and liquidus temperatures in K for liquids A and B. $x_{\rm sat,A},x_{\rm sat,B}$ are the LiCl mole fractions required for KCl saturation at 830~K in Table S17.}
\entry{\delta\overline H^{\rm E},\ \delta\overline S^{\rm E},\ \delta\mu}{B minus A for the partial molar excess enthalpy, partial molar excess entropy and chemical potential of KCl. Table S18 gives the entropy contribution as $-T\delta\overline S^{\rm E}$, so all three columns are in J/mol KCl.}
\entry{b,\ d}{In the temperature sensitivity calculation, maximum magnitude of a shared offset and its signed value, K.}
\end{symboltable}

\subsection{S8--S9. Phase amounts, heat balances and reported units}
\begin{symboltable}
\entry{\mathcal G(\xi),\ G_\ell^{\rm rel}}{Gibbs energies relative to unmixed pure crystals in J/mol of feed and J/mol of liquid, respectively. The change on crystallization is $\Delta G_{\rm feed}(\xi)=\mathcal G(\xi)-\mathcal G(0)$.}
\entry{m,\ m_{\max}}{Amount of liquid and its maximum allowed by both salt balances at a given $x$, mol per mole of feed.}
\entry{\mathcal P(x)}{Equilibrium probability density of the local LiCl mole fraction.}
\entry{M,\ q_{\rm complete}}{Feed molar mass in g/mol and heat of complete melting after subtracting sensible heating of the liquid, J/g of feed.}
\entry{\delta q,\ dm,\ dT}{Heat supplied along the equilibrium melting path in J/mol of feed and corresponding increments in liquid amount per mole of feed and temperature in K.}
\entry{p,\ T_{\rm Celsius}}{Reported KCl content in mol\% and temperature in $^\circ$C. Their conversion gives $x=1-p/100$ and $T$ in K by adding 273.15.}
\end{symboltable}
\end{singlespace}
