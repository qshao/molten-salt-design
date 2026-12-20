"""Collect a flat, portable LaTeX submission draft, without changing editable files."""

from pathlib import Path
import argparse
from zipfile import ZipFile, ZIP_DEFLATED


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("destination", type=Path)
    target = p.parse_args().destination
    base = Path(__file__).resolve().parents[1] / "paper"
    names = ["plain-language.txt"]
    for stem in ["manuscript", "supporting"]:
        names.extend([stem + ".tex", stem + ".pdf"])
    for stem in [
        "figure1",
        "figure2",
        "figure3",
        "figure4",
        "figure5",
        "figure6",
        "figureS1",
        "figureS2",
        "figureS3",
        "figureS4",
        "figureS5",
        "graphical",
    ]:
        names.extend([stem + ".eps", stem + ".pdf"])
    with ZipFile(target, "x", compression=ZIP_DEFLATED) as z:
        for name in names:
            if name.endswith(".tex"):
                s = (base / name).read_text()
                for include in ("notation.inc", "derivations.inc"):
                    s = s.replace(
                        r"\input " + include, (base / include).read_text().rstrip()
                    )
                for table in [
                    "binaries",
                    "binary-scores",
                    "binary-sources",
                    "binary-eutectics",
                    "controls",
                    "sensitivity",
                    "benchmark",
                    "observations",
                    "designs",
                    "activities",
                    "liquids",
                    "joint-events",
                    "joint-design",
                    "thermal",
                    "phase-pairs",
                    "widths",
                    "transfer-sensitivity",
                    "profile",
                    "heating",
                    "evidence",
                    "property-ranges",
                ]:
                    s = s.replace(
                        r"\input " + table + ".tex",
                        (base / (table + ".tex")).read_text().rstrip(),
                    )
                z.writestr(name, s)
            else:
                z.write(base / name, name)
    print(target, len(names), "files")


if __name__ == "__main__":
    main()
