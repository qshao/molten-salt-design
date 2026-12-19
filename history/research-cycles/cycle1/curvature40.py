"""Build fixed-composition energy enclosures from the earlier physical model.

The C++ interval calculation checks arbitrary compositions, including smaller
faces.  A successful double-precision subdivision is numerical evidence.  This
script never derives material parameters from observed mixtures.
"""

from itertools import combinations
from pathlib import Path
import os
import subprocess
import tempfile

import numpy as np

from context40 import OUT, OPS, save
from core import features
from route import assign, bridge
from enclose36 import serialize, V12, ORDER

HERE = Path(__file__).resolve().parent
HALIDES = ("F", "Cl")
RANGES = (450, 500, 600, 750, 1000, 1250, 1500)


def extend(a, version):
    if version == "off":
        return {}
    if version == "published":
        return {k: v for k, v in OPS.items() if k[1] == a}
    opts = {}
    for triple in combinations(ORDER, 3):
        key = "".join(triple), a
        opts[key] = assign(
            features(*key), "field", "m10", "b5" if version == "extrapolate" else "b4"
        )
    result = bridge(opts)
    if version == "extrapolate":
        assert all(OPS[k] == v for k, v in result.items() if k in OPS)
    return result


def encode(ops):
    # b=constant, m=minus log cosh, q=linear. Input includes only actual terms.
    terms = []
    for (key, a), code in ops.items():
        if code == "none":
            continue
        ids = [ORDER.index(z) for z in key]
        assert ids == sorted(ids)
        bias = 0.0
        w = np.zeros(3)
        if code[0] == "b":
            bias = np.log(6 / int(code[1:]))
        else:
            assert code[0] in ("q", "m")
            w[int(code[1])] = 1
            w[int(code[2])] = -1
        terms.append(" ".join(map(str, [*ids, int(code[0] == "m"), bias, *w])))
    return str(len(terms)) + "\n" + "\n".join(terms) + "\n"


def run(exe, version, a, t0, t1, rel=0.10, cap=10000000):
    text = serialize(V12, a, t0, t1, rel, cap) + encode(extend(a, version))
    res = subprocess.run(
        [str(exe)], input=text, capture_output=True, text=True, check=True
    )
    row = res.stdout.split()
    return dict(
        version=version,
        halide=a,
        low=t0,
        high=t1,
        rel=rel,
        certified_numeric=int(row[0]),
        boxes=int(row[1]),
        depth=int(row[2]),
        stop_box=" ".join(row[3:]),
    )


def compile_exe(dest):
    subprocess.run(
        [
            "c++",
            "-O3",
            "-ffp-contract=off",
            "-std=c++17",
            str(HERE / "curvature40.cpp"),
            "-o",
            str(dest),
        ],
        check=True,
    )


def sweep(exe, version, rel, cap=10000000):
    for a in HALIDES:
        for t0, t1 in zip(RANGES, RANGES[1:]):
            row = run(exe, version, a, t0, t1, rel, cap)
            print(*row.values(), flush=True)
            yield row


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "confirm"
        compile_exe(exe)
        for version in os.getenv(
            "CURVATURE_MODE", "published extrapolate alternative"
        ).split():
            save(OUT / ("stability_" + version + ".csv"), sweep(exe, version, 0.10))
