# Reproducing the six-hour investigation

Use `Frontiers.zip` from the project workspace. The archive is a snapshot with paths relative to the project root, including upstream inputs, scientific notes, the study scripts, outputs and the brief. The ZIP itself is distributed separately from its contents. Use a fresh extraction. The replay overwrites generated outputs in that extraction. For verification keep Python assertions enabled. No external API, network or molecular simulation is needed once the Python and build dependencies are available.

## Check an extracted copy

From the directory containing the download, on Linux with bash, unzip and GNU coreutils, run

```bash
mkdir -p molten-salt-review
unzip -q Frontiers.zip -d molten-salt-review
cd molten-salt-review
sha256sum --quiet -c MANIFEST.sha256
sha256sum --quiet -c research-cycles/frozen.sha256
cd research-cycles/frontiers
```

Install [the tested numerical packages](requirements.txt) in a suitable Python environment. I used CPython 3.13.11 on Linux, NumPy 2.5.0, SciPy 1.18.0, pandas 2.3.3, mpmath 1.3.0, Clarabel 0.11.1 and Matplotlib 3.11.0. SciPy supplies the LP solver. Some original studies are imported directly from Python files. Use the preserved directory structure. Full replay requires a C++17 compiler on PATH as c++. The figure scripts use a noninteractive Matplotlib backend. Building the included PDF uses pdfLaTeX, Latin Modern, geometry, amsmath, booktabs, graphicx, xcolor, fancyhdr, microtype and hyperref.

```bash
python -m pip install -r requirements.txt
bash replay.sh check
```

The short check regenerates the principal LiCl–KCl proofs from stored witnesses with the Python standard library and mpmath. It covers the full interior series, every single omission, opposing liquid examples, all minimum designs, assay errors, the stable curve and the heat uncertainty tests. It uses no numerical optimizers and requires no compiler. Run after extraction or a full replay. The check scripts share interval primitives. This is an implementation check separate from the searches. External mathematical review remains necessary.

## Full calculation

```bash
bash replay.sh > replay.log 2>&1
bash report.sh
```

Use a fresh copy for comparison. From its top level, rerun the manifest check. Compare results with appropriate numerical tolerances across numerical libraries, compiler versions and machines. Files that encode witnesses can change when nearby optima are returned. Numerical work and proofs have different status. Read the assumptions and solver exceptions in the relevant folder. To exercise individual stages, pass one stage name to replay.sh. Order is theory, physics, transfer, binary, solids, forecast, extra, final and plots. The extra and final stages use earlier tables. The final stage takes the longest design extensions only after the base design proofs exist. The separate report build is optional.

For a clean run without prior results, extract into a new directory with the following command, then run the full calculation there. Verify the original ZIP in an unmodified copy first.

```bash
unzip -q Frontiers.zip -d clean -x 'research-cycles/frontiers/results/*'
cd clean/research-cycles/frontiers
bash replay.sh > replay.log 2>&1
bash report.sh
```

The launcher checks seven upstream hashes before each stage. The snapshot retains earlier historical documents to trace dependencies. Their old plans and commands do not define the current run. The launcher regenerates the new results only. It does not rerun historical model selection, fetch papers, redigitize figures or recover the original laboratory data. URLs and transcriptions are documented in the study notes. The archive builder [bundle.py](bundle.py) uses the original workspace and the inherited [packing rules](../pack.py).

## Verification performed

I ran the stages on a fresh extraction without any of the frontiers results. A shell session ended during the extra stage. I restarted that stage, then reran final, the short proof suite and figures after the last additions. All **305 files** under results matched the working results byte for byte on this machine. The complete results tree contains exploratory failures and intermediate witnesses. Its file count is not a sample count. The report and plots are outside that tree.
