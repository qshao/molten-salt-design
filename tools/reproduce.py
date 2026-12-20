"""Regenerate article calculations in a new directory without reference outputs."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
DOCUMENTS = ("manuscript", "supporting")


def compare(a, b, location):
    """Keep identifiers and structure exact. Allow small floating-point differences."""
    if type(a) is not type(b):
        raise ValueError(f"{location} changed type")
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError(f"{location} changed fields")
        for key in a:
            compare(a[key], b[key], f"{location}.{key}")
    elif isinstance(a, list):
        if len(a) != len(b):
            raise ValueError(f"{location} changed length")
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f"{location}[{i}]")
    elif a != b:
        if isinstance(a, (int, bool)):
            raise ValueError(f"{location} expected {a}, found {b}")
        try:
            close = math.isclose(float(a), float(b), rel_tol=1e-8, abs_tol=1e-7)
        except (TypeError, ValueError):
            close = False
        if not close:
            raise ValueError(f"{location} expected {a!r}, found {b!r}")


def contents(path):
    with path.open() as stream:
        if path.suffix == ".json":
            return json.load(stream)
        if path.suffix == ".csv":
            return list(csv.reader(stream))
        raise ValueError(f"Unknown output format {path}")


def check_results(expected, actual, exact=False):
    names = {p.name for p in expected.iterdir() if p.is_file()}
    generated = {p.name for p in actual.iterdir() if p.is_file()}
    if not names or names != generated:
        raise ValueError(f"Different result files {sorted(names ^ generated)}")
    different = []
    for name in sorted(names):
        a, b = expected / name, actual / name
        if a.read_bytes() != b.read_bytes():
            compare(contents(a), contents(b), name)
            different.append(name)
    print(
        f"Compared {len(names)} results, {len(names) - len(different)} byte-identical"
    )
    if different:
        print("Within tolerance only", *different)
        if exact:
            raise ValueError("Exact reproduction requested")


def check_paper(work, exact):
    old, new = ROOT / "paper", work / "paper"

    def outputs(directory):
        return {
            p.name
            for p in directory.iterdir()
            if p.suffix in (".pdf", ".eps", ".png", ".tex")
        }

    mismatch = outputs(old) ^ outputs(new)
    if mismatch:
        raise ValueError(f"Different paper files {sorted(mismatch)}")
    tables = [p for p in old.glob("*.tex") if p.stem not in DOCUMENTS]
    for p in tables:
        if p.read_bytes() != (new / p.name).read_bytes():
            raise ValueError(f"Different printed values in {p.name}")
    print(f"Matched {len(tables)} generated table files")
    different = []
    for p in sorted(old.iterdir()):
        if p.suffix not in (".pdf", ".eps", ".png"):
            continue
        output = new / p.name
        if not output.stat().st_size:
            raise ValueError(f"Empty {output}")
        if p.read_bytes() != output.read_bytes():
            different.append(p.name)
    for stem in DOCUMENTS:
        log = (new / (stem + ".log")).read_text()
        if any(
            s in log for s in ("LaTeX Warning:", "Overfull", "undefined references")
        ):
            raise ValueError(f"Review {stem}.log")
        texts = [
            subprocess.check_output(["pdftotext", "-layout", d / (stem + ".pdf"), "-"])
            for d in (old, new)
        ]
        if texts[0] != texts[1]:
            raise ValueError(f"Different extracted text or layout in {stem}.pdf")
    print("Manuscript and supporting information match in extracted text and layout")
    if not different:
        print("All figures and both PDFs are byte-identical")
    else:
        print("Review differing figure or document bytes", *different)
        if exact:
            raise ValueError("Exact reproduction requested")


def reproduce(work, paper, exact):
    # Only original inputs enter the build. The reference tables stay outside it.
    for name in ("history", "src", "tools", "tests"):
        shutil.copytree(
            ROOT / name,
            work / name,
            ignore=shutil.ignore_patterns("__pycache__", "*.egg-info"),
        )
    (work / "docs").mkdir()
    shutil.copy2(ROOT / "docs/history.sha256", work / "docs")
    shutil.copy2(ROOT / "Makefile", work)
    if paper:
        for name in ("README.md", "CITATION.cff"):
            shutil.copy2(ROOT / name, work / name)
        (work / "paper").mkdir()
        for name in (
            "manuscript.tex", "supporting.tex", "figures.py",
            "notation.inc", "derivations.inc", "README.md",
        ):
            shutil.copy2(ROOT / "paper" / name, work / "paper")
    env = dict(
        os.environ,
        PYTHONPATH=str(work / "src"),
        MPLCONFIGDIR=str(work / ".mpl"),
        PYTHONNOUSERSITE="1",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHON=sys.executable,
    )

    def run(*cmd):
        subprocess.run(cmd, cwd=work, env=env, check=True)

    run("make", "-j1", "integrity", "revision", "test", "verify", "forecast")
    check_results(ROOT / "results", work / "results", exact)
    if paper:
        run("make", "-j1", "paper")
        run(sys.executable, "tools/check_article.py")
        check_paper(work, exact)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, help="Keep a new build outside the repository"
    )
    parser.add_argument(
        "--numbers-only", action="store_true", help="Skip TeX and figure generation"
    )
    parser.add_argument(
        "--exact",
        action="store_true",
        help="Require matching bytes including PDF metadata",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable Python assertions")
    if args.output:
        path = args.output.resolve()
        if path == ROOT or ROOT in path.parents or path.exists():
            parser.error("Choose a new output directory outside the repository")
        path.mkdir(parents=True)
        reproduce(path, not args.numbers_only, args.exact)
    else:
        with TemporaryDirectory(prefix="saltbounds-") as temp:
            if ROOT in Path(temp).resolve().parents:
                parser.error("Set TMPDIR outside the repository")
            reproduce(Path(temp), not args.numbers_only, args.exact)


if __name__ == "__main__":
    main()
