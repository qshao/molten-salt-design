# A test for asymmetry that cancels the binary background

The caloric measurements in [heat42.py](heat42.py) cannot separate the entropic models from the reference. The new proposal compares **activities of neutral salts** in homogeneous liquids. Take a section with constant NaCl fraction n and let u be the LiCl fraction so the KCl fraction is 1−n−u. The u derivative of the molar Gibbs energy is μLiCl−μKCl. Subtract RT ln(xLi/xK) to obtain its excess value M up to a temperature-only constant.

At a given n use u=(1−n)/2−h, (1−n)/2 and (1−n)/2+h. Denote the unscaled second difference by D. Use the **same h** for the Li–K binary and define

    C = [D M(n) − D M(0)]/(RT).

Any cubic in the mole fractions has constant third derivative along this direction. It follows that C eliminates all regular and subregular binary terms including arbitrary temperature dependence, symmetric xLi xNa xK terms and all standard states. The radial term with an inverse composition average survives. It can be computed separately. The archived overlap and the proposed directional terms also survive. For g = −8700 θ u n(1−n−u)(2u+n), the added value is +104400 θ n h²/(RT). The reverse choice gives the negative. θ=1 or T/627.15. Because C acts on ln(γLiCl/γKCl), the sign and magnitude are observable without absolute standards.

At both 1100 and 1200 K take n=.30, h=.30. This gives 5/30/65, 35/30/35, 65/30/5 and 20/0/80, 50/0/50, 80/0/20 mol%. All pure salts are liquid in this range under project standards. Compare all final models, the external comparator and its reductions. Include possible fourth-order pair corrections, shared errors and composition sensitivity. Examine a second route with h proportional to the fraction of non-Na ions if a proportional change of the feed ratios is more convenient. No selection on future data.

## Calculations

[Six individual predictions per case](results/ratios.csv) and [contrasts](results/contrast.csv) follow from [activity42.py](activity42.py). For the symmetric section, the ideal log ratios also have zero second difference at both n. Taking a difference within a section eliminates a common additive offset in log activity. Use a validated route to **component** chemical potentials. Gas association, unequal sampling, reference-electrode drift, liquid junctions and response factors require separate controls if present. No experiment is claimed here.

| Model | C at 1100 K | C at 1200 K | C after removing the entire symmetric binary extension, 1100 K |
|---|---:|---:|---:|
| Study 38 | −0.0013 | −0.0011 | −0.0023 |
| SP | 0 | 0 | 0 |
| Full network with the Na–K–Li exchange | 0.1129 | 0.1183 | 0.1280 |
| Small modifier, energy | 0.3070 | 0.2814 | 0.3059 |
| Small modifier, entropy | 0.5393 | 0.5394 | 0.5382 |
| Large modifier, entropy | −0.5418 | −0.5417 | −0.5429 |

The reference's archived overlap term cancels within numerical precision on this path. Its small nonzero C comes from the radial coordinate. Compare the two scales separately. At 1100 K the activity ratio product exp(C) is about 1.71 for the entropy mechanism and 1.36 for the energy mechanism. For independent errors of equal standard deviation σ per measured log ratio the standard deviation of C is √12 σ. With bounded errors δ per ratio, the worst possible shift is 8δ. Separating 0.307 and 0.539 with nonoverlapping equal worst-case intervals would require δ below 0.0145 **before** accounting for any other errors. In practice propagate the full covariance as wᵀΣw, with w=(1,−2,1,−1,2,−1). A shared offset is harmless within a section. Any bias varying with composition can survive.

Column raw_dx sums the magnitudes of the weights times the range of the gradient of each log activity ratio. This is a first-order bound per unit fraction transferred within each sample. At 1100 K, a 0.001 transfer at each composition could move C by about 0.103 in the worst combination for smallS. For known compositions with the actual ideal mixing term removed it is about 0.0275. Propagate composition assays before drawing conclusions. A second path based on fixed Li/K host ratios of 10/90, 50/50, 90/10 with 0 and 30 mol% Na uses D M(n)/(1−n)² in place of D M(n). This provides a stronger signal (0.956 for smallS), with greater error amplification (12.16δ).

### How a binary term can mimic the mechanism

For symmetric Redlich–Kister extrapolation with terms xᵢxⱼ L₂,ᵢⱼ(xᵢ−xⱼ)², the contribution is 6nh²(L₂,LN−L₂,NK)/(RT). The LK contribution vanishes by symmetry. A difference of 17.4 kJ/mol would mimic the added energy term exactly, and about 30.5 kJ/mol the entropy term at 1100 K. On each relevant binary take M at xᵢ=.05,.35,.65,.95, using the chemical-potential difference in the i−j order. Its third forward difference divided by −96(.30)³ recovers L₂ for a quadratic Redlich–Kister series. Higher-order contributions remain a confounder. [controls42.py](controls42.py) checks the polynomial identity on every pair and [reports](results/controls.csv) the sensitivity to this subtraction.

An exact alternative for a chosen **symmetric binary extension** uses both excess component potentials on each binary. With v=(1+xᵢ−xⱼ)/2, p=(v,1−v) and b=xᵢxⱼ/[v(1−v)], the derivative along changing Li for K is

    ∂(b gᵢⱼ) = [p ∂b + b (1,−1) ∂v] · μᴱᵢⱼ.

Subtract these terms for the three pairs in each ternary feed before taking the second difference. [Coefficients and compositions](results/controls_inputs.csv) require independently calibrated binary excess potentials. This cancels differentiable binary models of any order under that extension. It is more sensitive to input uncertainty, with a sum of absolute weights of 23.56 counting the ternary contrasts. The extended binary-only models return zero. Other extrapolations have different residuals. A positive result would support a directional interaction relative to the chosen controls. It cannot select a unique microscopic mechanism or establish electronic charge transfer.

## Calorimetry for the complementary question

[heat42.py](heat42.py) computes [the heats](results/calorimetry.csv) and [asymmetric pairs](results/asymmetry.csv), per mole of final salt, at 1100, 1120 and 1200 K. Mix binary liquid LiCl/NaCl 68/32 with NaCl/KCl 32/68 in molar proportions 42/68 and 26/68 at 1120 K. For the final 42/32/26 composition subtract the heat of each binary stock times its proportion from the integral ternary heat of mixing. The new mechanism has zero value on each stock.

| Model | Stock mixing heat, J/mol | Integral mixing heat, J/mol |
|---|---:|---:|
| Study 38 or smallS | −1690 | −2433 |
| smallH | −2043 | −2786 |
| SP | −1947 | −2755 |
| Full network with ternary exchange | −2204 | −3032 |
| Thermal reduction with ternary exchange | −2148 | −2978 |

Why these feeds? Put n=xNa and d=xLi−xK. The energy separation is 8700 n × ((1−n)²−d²) × (1+d)/4. It is zero on all edges. Its unique interior maximum has xLi=√3/4, xNa=(3−√3)/4 and xK=1/4. The rounded layout retains 352.65 of the 353.18 J/mol separation. A combined uncertainty half-width of 176 J/mol per alternative is already near the limit for nonoverlap. A second contrast swaps 60/25/15 with 15/25/60. Stock heat differences are −248 and −72 J/mol for smallH and smallS. The two simple corrections have identical excess heat capacities. At present these are discriminating predictions with uncertain backgrounds.
