% Shared by the article and Appendix A of the Supporting Information.
\newenvironment{symboltable}{%
  \par\noindent\begin{tabular}{@{}>{\raggedright\arraybackslash}p{0.215\linewidth}
  >{\raggedright\arraybackslash}p{\dimexpr0.785\linewidth-2\tabcolsep\relax}@{}}
  \toprule
  \textbf{Symbol} & \textbf{Definition}\\\midrule
}{\bottomrule\end{tabular}\par}
\newcommand{\entry}[2]{\ensuremath{#1} & #2\\[2pt]}
\begin{singlespace}
\footnotesize
\renewcommand{\arraystretch}{1.05}
\noindent Compositions count neutral salt formula units. Molar mixing properties refer to one mole of mixture. Partial molar properties refer to one mole of the indicated salt. Fractions, activities and reduced quantities are dimensionless.

\subsection{Roman symbols}
\begin{symboltable}
\entry{a,b}{Coefficients of the excess entropy expression $f=x(1-x)(a+bx)$.}
\entry{a_i,\ a_i^\ell,\ a_i^{\rm s}}{Activity of salt $i$. In the melt $a_i=a_i^\ell=x_i\gamma_i$. Each phase uses its pure component at the same $T,P$ as standard state.}
\entry{C_p,\ C_p^{\rm E}}{Molar isobaric heat capacity and its excess value, J/(mol K).}
\entry{f}{Reduced excess entropy, $-S^{\rm E}/R$.}
\entry{f_{\rm s}}{Equilibrium fraction of salt formula units in the solid phase.}
\entry{g}{Reduced molar Gibbs energy of mixing, $G_{\rm mix}/(RT)$.}
\entry{G_{\rm mix},\ G^{\rm E}}{Molar Gibbs energy of mixing and excess Gibbs energy, J/mol. The latter equals $H^{\rm E}-TS^{\rm E}$.}
\entry{h}{Reduced enthalpy of mixing, $H^{\rm E}/[R(1000\,{\rm K})]$.}
\entry{H^{\rm E}}{Molar enthalpy of mixing relative to pure liquids, J/mol. In Figure~4a, $H_1^{\rm E}$ and $H_2^{\rm E}$ refer to two liquid descriptions.}
\entry{i,\ s_i}{Salt component and its indicator, 1 for the first salt and 0 for the second.}
\entry{L}{Upper bound on the change in $y''$ per unit change in LiCl mole fraction, with $y=f$ or $h$.}
\entry{N}{Number of salt formula units in the region used to evaluate composition fluctuations.}
\entry{P}{Pressure, Pa.}
\entry{q(x),\ q_i}{Molar transfer enthalpies of a mixture and a pure salt from solid at 298.15~K to liquid at 1070.51~K after temperature corrections, J/mol.}
\entry{Q_{\rm E}}{Heat of fusion per mole of eutectic mixture at $T_{\rm E}$, J/mol.}
\entry{R}{Gas constant, $8.314462618$~J/(mol K).}
\entry{S^{\rm E}}{Molar excess entropy, J/(mol K).}
\entry{T,\ T_{\rm E},\ T_{\rm L}}{Absolute temperature, eutectic temperature and liquidus temperature (disappearance of the last crystal on heating), K.}
\entry{u,\ v}{Signed shifts of the pure KCl and LiCl transfer enthalpies, respectively, divided by their reported uncertainty half-widths.}
\entry{W}{Width of the allowed range of $\Delta\mu_{\rm KCl}$ at 830~K and $z=0.400$, J/mol KCl.}
\entry{W_x}{Interaction coefficient in $H^{\rm E}=W_x x(1-x)$, J/mol.}
\entry{w_{\rm E}}{Temperature half-width assigned to the earlier thermal arrest, K.}
\entry{x,\ x_i}{Mole fraction of the first salt listed (LiCl for LiCl--KCl) and liquid mole fraction of component $i$.}
\entry{x^\ell,\ x_{\rm E}}{Mole fractions of the first salt in the equilibrium liquid and at the eutectic.}
\entry{x_{\rm sat}}{Liquid LiCl mole fraction at saturation with pure KCl at the stated $T,P$. It equals $x^\ell$ when liquid and pure KCl coexist.}
\entry{x_1,\ x_2}{Compositions compared in the curvature bound. In the drop data the indices identify individual mixtures.}
\entry{y}{Either reduced function, $f$ or $h$, in the curvature bound.}
\entry{z}{Overall LiCl mole fraction of the feed, including any solid.}
\end{symboltable}
\clearpage
\subsection{Greek symbols}
\begin{symboltable}
\entry{\gamma_i}{Activity coefficient of salt $i$ on the mole fraction scale.}
\entry{\Gamma}{Thermodynamic factor of the binary liquid, $x(1-x)g''$. Ideal mixing gives $\Gamma=1$.}
\entry{\Delta_{\rm fus}G_i^*,\ \Delta_{\rm fus}H_i^*}{Molar Gibbs energy and enthalpy of fusion of pure salt $i$ at $T$, liquid minus crystal, J/mol.}
\entry{\Delta G_{\rm feed}(\xi)}{Change in Gibbs energy on crystallizing KCl from an initially homogeneous melt at fixed $T,P$, J/mol of initial feed.}
\entry{\Delta h_i}{Enthalpy of dissolving a differential amount of pure crystal $i$ in the melt, $\Delta_{\rm fus}H_i^*+\overline H_i^{\rm E}$, J/mol of $i$.}
\entry{\Delta\mu_i}{Driving force for crystallization, $\mu_i^\ell-\mu_i^{\rm s,*}$, J/mol of $i$. Positive values favor precipitation of pure $i$. Zero denotes saturation with that crystal.}
\entry{\delta\mu_{\rm KCl},\ \delta T_{\rm L}}{In the LiCl--KCl example, B minus A in KCl chemical potential, J/mol KCl, and liquidus temperature, K. For Table 4 the convention is SP minus symmetric.}
\entry{\delta x,\ \langle(\delta x)^2\rangle}{Local deviation from the mean LiCl mole fraction and its equilibrium mean square.}
\entry{\mu_i^\ell,\ \mu_i^{\ell,*},\ \mu_i^{\rm s,*}}{Chemical potentials of salt $i$ in the melt, in the pure liquid and in the pure crystal, respectively, J/mol of $i$.}
\entry{\xi}{Moles of KCl crystallized per mole of initial feed. When only pure KCl crystallizes, the equilibrium value is $f_{\rm s}$.}
\end{symboltable}

\subsection{Subscripts, superscripts and operators}
\begin{symboltable}
\entry{\mathrm{A},\ \mathrm{B}}{The two liquids in a comparison, ordered by increasing liquidus temperature at the feed. For example, $T_{\rm L,B}$ refers to liquid B.}
\entry{\mathrm{E},\ \mathrm{L},\ p}{Subscripts for eutectic conditions, the liquidus and constant pressure, respectively.}
\entry{\mathrm{feed},\ \mathrm{fus},\ \mathrm{mix},\ \mathrm{sat}}{Initial feed basis, fusion, mixing and saturation, respectively. A temperature subscript such as 630 or 900 specifies the temperature in kelvin.}
\entry{^{\rm E},\ ^\ell,\ ^{\rm s},\ ^*}{Superscripts for excess property, liquid, solid and pure component, respectively.}
\entry{\overline H_i^{\rm E},\ \overline S_i^{\rm E}}{An overbar denotes a partial molar property. Units here are J/mol of $i$ and J/(mol of $i$ K), respectively.}
\entry{',\ '',\ ^{(3)}}{First, second and third derivatives with respect to $x$ at fixed $T,P$. Derivatives of $\Delta G_{\rm feed}$ are with respect to $\xi$.}
\entry{\partial,\ d,\ \ln}{Partial derivative, ordinary differential and natural logarithm. In integrals $u$ is a running composition or amount crystallized, according to the limits.}
\end{symboltable}

\subsection{Abbreviations and sample labels}
\noindent DSC denotes differential scanning calorimetry, RMS denotes root mean square, and SP denotes the Sangster and Pelton assessment. JANAF refers to the Joint Army--Navy--Air Force thermochemical tables. B1--B14 label the mixtures of Basin et al. B11 contains 40~mol\% LiCl.

\medskip
\noindent Li, Na, K, Rb and Cs denote lithium, sodium, potassium, rubidium and cesium. F and Cl denote fluorine and chlorine. The salts contain monovalent cations and fluoride or chloride anions. The superscript in $^{35}$Cl gives the mass number of the chlorine isotope. LaCl$_3$ denotes lanthanum(III) chloride.
\par\medskip
\noindent In the five-binary comparison and Section S10, SP and sym denote the published and symmetric entropy functions. $\delta$ denotes SP minus symmetric. The parameter $\eta$ is the fraction of asymmetry restored and $n$ counts readings. For reading $j$, $e_j$ and $e_{j,\rm sym}$ are calculated minus observed temperatures and $d_j$ is the displacement of the observation, all in K.
\end{singlespace}
