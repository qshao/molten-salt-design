"""Bound curvature across the full simplex, then refine disputed intervals.

The specified levels are numerical analysis settings only. Halide, temperature,
law and threshold are always reported together. A time/box limit is inconclusive.
"""

import argparse
import csv
import tempfile
from pathlib import Path

from directed import HALIDES, RANGES, compile_exe, certify
from context40 import OUT


def compute(exe, levels, versions):
    for rel in levels:
        for version in versions:
            for a in HALIDES:
                for t0, t1 in zip(RANGES, RANGES[1:]):
                    row = certify(exe, version, a, t0, t1, rel)
                    print(*row.values(), flush=True)
                    yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--levels", nargs="+", type=float, default=[0.20, 0.25, 0.30])
    p.add_argument("--versions", nargs="+", default=["published", "extrapolate"])
    p.add_argument("--out", default="stress_curvature")
    args = p.parse_args()
    with (
        tempfile.TemporaryDirectory() as folder,
        (OUT / (args.out + ".csv")).open("w", newline="") as f,
    ):
        exe = Path(folder) / "test"
        compile_exe(exe)
        for j, r in enumerate(compute(exe, args.levels, args.versions)):
            if not j:
                w = csv.DictWriter(f, fieldnames=list(r), lineterminator="\n")
                w.writeheader()
            w.writerow(r)
            f.flush()
