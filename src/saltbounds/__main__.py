"""Run from the repository root, or specify a history directory."""

import argparse
from pathlib import Path
import json
from .data import observations
from .design import confirm_designs, confirm_assay
from .metrics import scores, benchmark


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=["verify", "predict", "benchmark"])
    parser.add_argument("--history", type=Path, default=Path("history"))
    parser.add_argument(
        "--inputs", nargs="+", default="B3 B4 B7 B10 B11 B12 B13".split()
    )
    args = parser.parse_args()
    points = observations()
    if args.task == "benchmark":
        print(
            json.dumps(benchmark(args.history / "research-plan/records.csv"), indent=2)
        )
        return
    if args.task == "verify":
        folder = args.history / "research-cycles/frontiers/results/forecast"
        selected, accepted = confirm_designs(folder)
        print(
            f"Verified {len(accepted)} seven-input designs and excluded all smaller sets."
        )
        for dx, ids, radius in confirm_assay(folder, accepted):
            print("assay", float(dx), len(ids), "inputs, bound (K)", float(radius))
        decisions = accepted[selected]
    else:
        from .search import predict

        if (
            len(args.inputs) < 2
            or not set(args.inputs) < points.keys()
            or len(set(args.inputs)) != len(args.inputs)
        ):
            parser.error(
                "choose at least two distinct inputs forming a proper subset of B1 to B14"
            )
        selected = set(args.inputs)
        training = {k: points[k] for k in args.inputs}
        decisions = {
            i: predict(training, i, x)[0]
            for i, (x, t) in points.items()
            if i not in selected
        }
    print("Training", *sorted(selected, key=lambda k: points[k][0]))
    print("target  xLiCl  midpoint_K  radius_K  observed_K")
    for i, p in sorted(decisions.items(), key=lambda q: points[q[0]][0]):
        x, t = points[i]
        print(
            f"{i:5} {float(x):7.4f} {float(p.center):11.5f} {float(p.radius):9.5f} {float(t):11.2f}"
        )
    print(
        scores(
            [p.center - points[i][1] for i, p in decisions.items()],
            [2] * len(decisions),
        )
    )


if __name__ == "__main__":
    main()
