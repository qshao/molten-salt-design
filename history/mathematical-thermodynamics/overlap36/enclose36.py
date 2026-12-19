"""Continuous stability enclosure of shared coordination response."""

import os
import subprocess
import tempfile
import multiprocessing as mp
from itertools import permutations
import numpy as np
from volume36 import params, Volume, ORDER
from fullbound36 import thermal, C1, ANIONS
from compatible36 import matrices
from ladder35 import save

V12 = Volume(12, "interchange", 6, 6)
V1 = Volume(12, "interchange", 1, 2)


def serialize(law, a, t0, t1, rel, cap=10000000, odd=None):
    lo, hi, b0, b1, k, d, eta = thermal(a, t0, t1)
    assert np.all(np.diff(k) < 0)
    assert all(np.all(np.diff(k * (d - r)) > 0) for r in (d[0], d[-1]))
    J, w = params(law, ORDER, a)
    W = np.zeros((5, 5, 5))
    for row, v in zip(J, w):
        for tri in permutations(np.flatnonzero(row)):
            W[tri] = v
    C = matrices(C1, ORDER, a)
    assert C.min() >= 0 and np.max(abs(np.diag(C))) == 0
    return (
        " ".join(
            map(
                str,
                [
                    cap,
                    eta,
                    b0,
                    b1,
                    law.n,
                    law.share,
                    rel,
                    *k,
                    *d,
                    *lo.ravel(),
                    *hi.ravel(),
                    *C.ravel(),
                    *(np.zeros(25) if odd is None else odd.ravel()),
                    *W.ravel(),
                ],
            )
        )
        + "\n"
    )


def calc(task):
    path, law, a, t0, t1, rel, cap = task
    v = (
        subprocess.run(
            [path],
            input=serialize(law, a, t0, t1, rel, cap),
            text=True,
            capture_output=True,
            check=True,
        )
        .stdout.strip()
        .split()
    )
    return [law.key, a, t0, t1, rel, *map(int, v[:3]), "/".join(v[3:])]


def main():
    with tempfile.TemporaryDirectory() as tmp:
        path = tmp + "/enclose"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "curvature36.cpp",
                "-o",
                path,
            ],
            check=True,
        )
        tasks = [
            (path, v, a, t0, t1, 0.10, 10000000)
            for v in (V1, V12)
            for a in ANIONS
            for t0, t1 in [
                (450, 500),
                (500, 600),
                (600, 750),
                (750, 1000),
                (1000, 1250),
                (1250, 1500),
            ]
        ]
        with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
            out = []
            for q in pool.imap(calc, tasks, chunksize=1):
                out.append(q)
                print(q[:8], flush=True)
    save(
        "volume_certificate", "law a Tlo Thi fraction success boxes depth failure", out
    )


if __name__ == "__main__":
    main()
