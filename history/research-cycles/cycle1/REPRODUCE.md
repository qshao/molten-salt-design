# Reproducing cycle 1

Use the workspace with the archived mathematical-thermodynamics and research-plan directories at their original locations. From research-cycles/cycle1 use Python 3 with NumPy, SciPy, mpmath and Matplotlib. The C++ interval replay additionally requires a C++17 compiler on an IEEE binary64 host. The interval checker builds in a temporary directory. Do not enable fast math.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python provenance.py
python numerical_panel.py
python common_facet.py
python reaction40.py
python branch_panel.py
python verify_branch.py
python thermal_dual.py
python verify_thermal.py
python refine_thermal.py
python angles.py
python path_certificate.py
python missing_solid.py
python regress.py
python plot40.py
python directed.py
python stress_curvature.py
python refine.py
python extrema.py
python check40.py
~~~

The four steps from directed through extrema are the long checks. The saved tables permit a short audit with check40.py. The short audit verifies saved counts and interval coverage, recomputes rational cancellations and energy margins, checks frozen source hashes and scores, and tests the reported summaries. It does not repeat the subdivision trees. The curvature40 pilot has no role in the directed proof except supplying the original rule definitions.

Figure bounds use the signed endpoints of the nominal composition intervals, with fractions always on the simplex. Tabular widths remain external reported scales. The domain is common-halide mixtures. None of these calculations gives a safety limit or design validation.
