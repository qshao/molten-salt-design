# Reproducing the DFT inputs to DFT-SEAM

The [methods](manuscript.pdf#page=24) and [geometry details](supporting.pdf#page=30) specify the geometry and electronic calculations. [Pages S13–S14](supporting.pdf#page=13) give the force constants, thermal weighting and ring comparison. The separation between a calculation on a small group of ions and a model for the liquid is essential. DFT supplies local energies, forces and contact lengths. The statistical weights, shared-site counting, composition powers in Eq. 12 and thermal interpolation involve additional assumptions.

## Check the reported coefficients from existing electronic results

From the extracted manuscript directory with the analysis environment active, run

~~~bash
python dft_replay.py
python dft_check.py
~~~

The first command needs only NumPy and the supplied files. It reads the original JSON files in molten-shell.zip inside provenance/molten-cage.zip. No electronic calculation is launched. It reconstructs the Hessians, verifies the finite difference steps and positive curvature of the relaxed halide, recomputes the elastic and relaxed contributions, and checks the two optimized rings. These are the expected intermediate results, with molar energies in J/mol.

| Melt | Relative displacement d | Relaxation weight w | Elastic contribution | Relaxed contribution | J at the eutectic |
|---|---:|---:|---:|---:|---:|
| LiCl–KCl | 0.169232 | 0.027842 | 1241.435 | −701.009 | 1187.353 |
| LiF–KF | 2.129985 | 0.819391 | 4152.125 | 2774.099 | 3022.983 |
| NaCl–CsCl | 1.403968 | 0.663427 | 925.900 | 47.007 | 342.818 |
| NaF–RbF | 1.576779 | 0.713157 | 306.590 | 1585.944 | 1218.970 |

Each row uses five local compositions. Files with the suffix “species” use a distinct distance for each cation species. Both pure limits are stored under “local” because all four cations then have the same distance. The pure NaF radial calculation is stored under NC-F. Its geometry is identical to the pure NaF limit of NR-F. For the four embedded groups, use the midpoint of each distance range in molten-asymmetry/inputs.csv. The central halide is mobile and the external point charges remain fixed. Only the difference between the electronic energies of a displaced and centered halide at a given cation arrangement enters the relaxation energy.

NaF–CsF uses the two rings alone. The Na–F and Cs–F distances are 2.0733543462 and 2.6657883104 Å. Form the ratio using full precision to obtain 1.28573696 to eight decimal places. The second command checks the transfer into Eq. 12 and all six electronic structure choices in Table S9, and checks Table S8 against the archived coefficients. The full paper run also re-solves both liquidus branches using the supplied thermodynamic functions.

## Optional independent electronic calculation

Use a fresh environment for the original electronic structure software. The analysis dependencies in requirements.txt are for a different Python environment. The archived electronic runs used CPython 3.11.15 on Linux. From the same paper directory, run

~~~bash
python3.11 -m venv .venv-dft
source .venv-dft/bin/activate
python -m pip install numpy==2.4.6 scipy==1.17.1 pyscf==2.13.1
python dft_replay.py --prepare electronic-run
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python electronic-run/calculate.py
python dft_replay.py --read electronic-run
~~~

The preparation step requires a new directory. It copies the original source, input distances and starting ring geometries, leaving out all cached answers. The next step runs two neutral rings, twenty halide displacement calculations and eight pure salt radial calculations in series. Each involves several electronic solutions. Individual jobs use one PySCF thread and a PySCF memory setting up to 2100 MB. To resume an interrupted run, repeat the last two commands. Existing complete records in this directory will be reused. For an uninterrupted run the equivalent single command is `python dft_replay.py --recompute another-new-directory`.

To repeat the five additional ring choices in Table S9, use the same environment and run

~~~bash
QWORKERS=1 python electronic-run/molten-dft/rings.py nominal grid large
~~~

The files in electronic-run/molten-dft/corrected record the two half-diagonals in bohr in the field v of the row indexed by stationary. Multiply their Euclidean norm by 0.529177210903 for the distance in Å. Table S9 reports both lengths to five places. The optional comparison for a new run checks the primary PBE0 level-2 calculation. The alternative calculations in Table S9 are checked from their original records by dft_check.py.

The new run stays separate from the archived results. The comparison tolerances in dft_replay.py are numerical checks, not experimental uncertainties. They allow 0.00002 Å for the lengths, 0.0001 for the two dimensionless quantities and 0.1 J/mol for the three energy columns. Investigate deviations before substituting new inputs. The thermal and shared-site terms on pages S22–S24 are also required to calculate liquidus temperatures from the four embedded groups.
