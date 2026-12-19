# Reproducing cycle 3

Extract the complete ZIP into a new directory. All manuscript-derived numerical inputs for these calculations are either in the archived project, embedded with their readers, or supplied as reduced tables. Access to repositories of journal PDFs is unnecessary for the numerical replay. The article texts are not bundled. Use the cited editions for independent source checking.

~~~sh
# In the root of the extracted package
sha256sum -c MANIFEST.sha256 --quiet
sha256sum -c research-cycles/frozen.sha256 --quiet
cd research-cycles
sha256sum -c cycle1.sha256 --quiet
sha256sum -c cycle2.sha256 --quiet
sha256sum -c cycle3.sha256 --quiet
cd cycle3
bash replay.sh
cd ..
sha256sum -c cycle3.sha256 --quiet
~~~

The last command is an exact comparison in the same environment. Run in a disposable copy since the scripts regenerate results. The reference run used Python 3.13.11, NumPy 2.5.0, SciPy 1.18.0, mpmath 1.3.0 and Matplotlib 3.11.0 on Linux. Use ordinary Python with assertions enabled. Thread counts, chart backend and the dependency order are in [replay.sh](replay.sh). Allow up to four workers. Different libraries, BLAS, platforms or font versions can change numerical last digits and PDF bytes. Review the checks in the scripts before interpreting a hash mismatch. The separate cycle 1 and cycle 2 instructions are [here](../cycle1/REPRODUCE.md) and [here](../cycle2/REPRODUCE.md).

## What has been verified

In a clean unpacked copy, moved the whole third-cycle results directory out of the way, ran all stages, compared the file lists and checked all 116 exact output hashes. The 115 CSV tables and four-page PDF reproduced byte for byte. This uses confirmed earlier cycle records as inputs. It does not repeat the entire six-hour exploration or independently verify the historical measurements. The numerical replay took approximately 140 seconds here. No missing observation was filled with a prediction.

## Reading the code and results

* source42 through sp42 examine the LiF–NaF–CsF section and thermal bounds. value42, support42 and witness42 analyze allowed Gibbs values and slopes. conserved42, testbalance42 and checks42 compare the constrained populations including held-out folds.
* The chloride scripts from nacl42 through probe42 address NaCl–RbCl. For LiCl–NaCl–KCl use path42, score_network42, shared42 and basin42 for the source tables. lattice42, coex42 and fractions42 solve free-energy competition. transfer42, direction42 and challenge42 test the new rules. W=0 labels the archived crystal configuration. Other W entries are J/mol of solid.
* certify42, invariant_check42, liquid_bound42, stable42, derivative42 and dilute42 verify the stability and derivative statements. section42 and branch42 distinguish a locus from a phase switch. latent42 calculates the heat step. resolution42 and design42 compare fixed feeds under composition perturbations. heat42, activity42 and controls42 generate experimental predictions. caloric42 tests the prior LiCl–KCl data. group42 combines only the four specified chloride systems and evaluates withholding. plot42 generates the PDF from the saved numerical tables.
* L,N,K,R,C in the calculations mean Li,Na,K,Rb,Cs. F or Cl identifies the common anion. Fractions separated by slashes follow the system's cation order. Signed errors are calculated minus observed, K. Energies are J/mol salt unless indicated. Tables called latent_check and design_phases contain equilibrium calculations. The optical and DSC comparisons are explicitly qualified in [DING.md](DING.md).
