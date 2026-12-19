"""Controlled changes of the local constraints and shared-cation energies."""

from itertools import product
import csv
from multiprocessing import Pool
from base import OUT, TB
from binary import Binary, score, SCORES
from bridge import Star, initial
from coupled import fit
import numpy as np


def parameter_cases():
    # Alternatives to equal stiffness defined in terms of distance contrast.
    for plan in ["compact", "planar", "wide", "extreme"]:
        for scheme, e in [("shared", 0.0), ("shared", 1.0), ("soft", 1.0)]:
            for n in [0, 1, 2]:
                for ratio in [1.0, (1.85 / 2.70) ** 3, (2.70 / 1.85) ** 3]:
                    yield plan, scheme, e, n, ratio, "flat"
    for scheme, e in [("shared", 0.0), ("shared", 1.0), ("soft", 1.0)]:
        for n, bias in product(range(3), ["field", "square"]):
            for ratio in [1.0, (1.85 / 2.70) ** 3, (2.70 / 1.85) ** 3]:
                yield "compact", scheme, e, n, ratio, bias


def scan(args):
    plan, scheme, e, n, ratio, bias = args
    m = Star(plan, n=n, elastic=e, scheme=scheme, ratio=ratio, bias=bias)
    starts = np.array(initial(n, e))
    starts[:, 2] *= 2 / (1 + ratio)
    pars = fit(m, starts=starts)
    out = []
    for par in pars:
        f = Binary(m, par)
        try:
            ans = score(f)
            cond = np.array(
                [
                    f(x, t)[:11]
                    for x in np.arange(0.05, 1, 0.05)
                    for t in [TB, 975.0, 1176.0, 1360.0]
                ]
            )
            out.append(
                [*args, "ok", *par, *ans, min(cond[:, 2]), min(cond[:, 5]), min(cond[:, 10])]
            )
        except (ArithmeticError, ValueError, AssertionError):
            out.append([*args, "failed_path", *par, *[np.nan] * 21])
    if not out:
        out.append([*args, "no_root", *[np.nan] * 24])
    return out


def run():
    fields = "plan scheme elastic n ratio bias status E h J " + SCORES + " minCp min_order min_det"
    with Pool(6) as pool, (OUT / "bridge_screen.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields.split())
        for i, rows in enumerate(pool.imap(scan, parameter_cases())):
            for row in rows:
                assert len(row) == len(fields.split())
                w.writerow(row)
            if i % 20 == 0:
                f.flush()
                print(i, flush=True)


if __name__ == "__main__":
    run()
