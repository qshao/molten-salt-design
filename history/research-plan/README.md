# Molten halide research plan and independent reviews

Read **Research_plan.pdf** first. Sections 10–13 contain the new results and proposed work. Section 18 records the review decisions. The two original AI reviews are in **reviews/**. The main report reflects the follow-up calculations. A suggestion in a review may already have been tested and rejected.

The project archive is a retrospective comparison. The two-feed results assume the stated events, compositions, phases and standard states. The 10 K target and the reported experimental widths are separate criteria.

## Reproduction

The ZIP includes the unpacked computational inputs from the Study 39 distribution under mathematical-thermodynamics. In the full workspace the scripts use the sibling mathematical-thermodynamics folder. Run from the directory containing this file. Use Python 3.13 with the versions in mathematical-thermodynamics/overlap36/requirements.txt. In the workspace that file is one directory above research-plan under the same subpath.

    sha256sum -c CHECKSUMS
    python review_checks.py
    python shell_screen.py
    python geometry_control.py

The first command applies to an extracted ZIP before running any scripts. The scripts overwrite their own CSV outputs. No network calls or new simulations are required. On other systems minor numerical differences can occur. Python assertions must be enabled.

- review_checks.csv and control.csv report the two-feed tests. The weighted sums have units of J/mol. The error floors are in K. The energy-only test uses normalized weights proportional to the entropy-test weights, with the first two multiplied by the ratio of the low to high temperatures.
- shell_screen.csv and shell_summary.csv compare the archived model with one parameter-free change. Errors are calculated minus reported temperatures. The mix of historical events limits interpretation of a liquidus score.
- geometry.csv decomposes each fixed-solid projection at the original solidus geometry.
- records.csv, comparisons.csv, diagnosis.csv and witness.csv are unchanged earlier tables. EVIDENCE.md explains their construction.

The Markdown files contain additional links into the full historical workspace. The archive includes dependencies for the new checks and omits the full historical library. The PDF is self-contained. Earlier plan files are preserved in archive/Before_independent_reviews.zip in the workspace.
