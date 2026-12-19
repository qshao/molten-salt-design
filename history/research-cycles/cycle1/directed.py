"""Outward-rounded Hessian certificates for the frozen numerical model.

Interpret the inherited scale arrays as constants. Recompute the temperature
bounds from the statistical partition using mpmath intervals, and pad input to
include decimal conversion of the inherited float and nearest neighbours.
"""

from itertools import permutations
from pathlib import Path
import os
import subprocess
import tempfile

import numpy as np
from mpmath import iv
from context40 import OUT, R, save, correction
from curvature40 import HERE, extend, RANGES, HALIDES
from fullbound36 import ORDER, C1, thermal
from compatible36 import matrices
from rubidium36 import state_args
from enclose36 import V12
from volume36 import params, shift
from orientation36 import center

iv.dps = 50


def rounded(x):
    return iv.mpf(float(x))


def interval(a, b=None):
    if b is None:
        b = a
    lo = float(iv.mpf(a).a)
    hi = float(iv.mpf(b).b)
    return [float(np.nextafter(lo, -np.inf)), float(np.nextafter(hi, np.inf))]


def pair_bounds(a, low, high):
    d, k, eta, w, parts, chi = state_args(ORDER, a, "S")
    lo, hi = thermal(a, low, high)[:2]
    assert np.array_equal(w, w.T) and np.array_equal(chi, chi.T)
    for weights, energies, offset in parts:
        assert np.array_equal(weights, weights.T) and np.array_equal(
            energies, energies.T
        )
    rt = rounded(R)
    lower = 1 / (rt * high)
    upper = 1 / (rt * low)
    mid = (lower + upper) / 2
    result = []
    for i, j in np.ndindex((5, 5)):

        def point(b):
            y = rounded(w[i, j]) * b + rounded(chi[i, j])
            h = rounded(w[i, j])
            for weights, energies, offset in parts:
                mult = rounded(weights[i, j])
                assert mult >= 0
                e = rounded(energies[i, j])
                c = rounded(offset)
                z = iv.exp(e * b - c)
                q = 1 / (1 + iv.exp(c))
                y += mult * (b * q * e - iv.log((1 + z) / (1 + iv.exp(-c))))
                h += mult * e * (q - z / (1 + z))
            return y, h

        y0 = point(lower)[0]
        y1 = point(upper)[0]
        ym, h = point(mid)
        # The second derivative of each term is -mult*e^2*p*(1-p).
        lbound = min(y0.a, y1.a)
        hbound = ym + abs(h) * (upper - lower) / 2
        assert (
            abs(float(lbound) - lo[i, j]) < 1e-11
            and abs(float(hbound.b) - hi[i, j]) < 1e-11
        )
        result.append(interval(lbound, hbound))
    return result


def encode(version, a, low, high, ratio=0.10, limit=12000000):
    coeffs = []
    d, k, eta, *_ = state_args(ORDER, a, "S")
    coeffs.extend(
        [
            interval(1 / iv.mpf(6)),
            interval(1 / rounded(R) / high, 1 / rounded(R) / low),
            interval(ratio),
        ]
    )
    coeffs.extend(interval(float(f)) for f in [*k, *d])
    coeffs += pair_bounds(a, low, high)
    C = matrices(C1, ORDER, a)
    assert C.min() >= 0 and np.diag(C).max() == 0
    coeffs.extend(interval(float(v)) if v else [0.0, 0.0] for v in C.ravel())
    W = np.zeros((5, 5, 5))
    J, w = params(V12, ORDER, a)
    assert min(w) > 0 and V12.n == 12 and V12.share == 6
    for row, v in zip(J, w):
        for triple in permutations(np.flatnonzero(row)):
            W[triple] = v
    coeffs.extend(interval(float(v)) if v else [0.0, 0.0] for v in W.ravel())
    ops = extend(a, version)
    terms = []
    for (key, hal), code in ops.items():
        if code == "none":
            continue
        assert hal == a
        ids = [ORDER.index(z) for z in key]
        bias = [0, 0]
        w = [0, 0, 0]
        if code.startswith("b"):
            bias = interval(iv.log(6 / iv.mpf(int(code[1:]))))
            assert bias[0] - 1.0e-15 <= np.log(6 / int(code[1:])) <= bias[1] + 1.0e-15
            bias = [
                min(bias[0], float(np.log(6 / int(code[1:])))),
                max(bias[1], float(np.log(6 / int(code[1:])))),
            ]
        else:
            assert code[0] in ("q", "m")
            w[int(code[1])] = 1
            w[int(code[2])] = -1
        terms.append(" ".join(map(str, [*ids, int(code[0] == "m"), *bias, *w])))
    return (
        str(limit)
        + "\n"
        + "\n".join(" ".join(map(str, c)) for c in coeffs)
        + "\n"
        + str(len(terms))
        + "\n"
        + "\n".join(terms)
        + "\n"
    )


def compile_exe(dest):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fno-fast-math",
            str(HERE / "directed.cpp"),
            "-o",
            str(dest),
        ],
        check=True,
    )


def check(exe, version, a, low, high, ratio=0.10, seed=82402):
    # Compare noncoherent Hessians and radial ranges to independent
    # evaluations of the parent expressions at random interior compositions.
    rng = np.random.default_rng(seed)
    cases = []
    for alpha in [1.0, 0.25, 5.0]:
        for j in range(32):
            x = rng.dirichlet(np.full(5, alpha))
            if min(x) < 1e-11:
                continue
            delta = rng.random(5) * 0.02 if j % 2 else x * 1e-10
            X = np.stack(
                (np.maximum(0.0, x - delta), np.minimum(1.0, x + delta)), axis=1
            )
            cases.append((X, x, rng.uniform(low, high)))
    bins = "\n".join(" ".join(map(str, X.ravel())) for X, _, _ in cases)
    p = subprocess.run(
        [str(exe), "trace"],
        input=encode(version, a, low, high, ratio) + bins + "\n",
        capture_output=True,
        text=True,
        check=True,
    )
    rows = p.stdout.strip().splitlines()
    assert len(rows) == len(cases)
    ops = extend(a, version)
    d, k, eta, w, parts, chi = state_args(ORDER, a, "S")
    C = matrices(C1, ORDER, a)
    J = np.triu_indices(5)
    for (X, x, t), row in zip(cases, rows):
        v = np.fromstring(row, sep=" ")
        q = x @ k
        rad = x @ (k * d) / q
        assert v[0] <= q + 1e-8 and v[1] - 1.0e-12 <= rad <= v[2] + 1.0e-12
        h = (w + sum(center(t, *z, False) for z in parts)) / (R * t) + chi
        mat = 2 * x[:, None] * C
        h += (mat + mat.T + np.diag(2 * C @ x)) / (R * t)
        h += shift(V12, ORDER, a, x)[2] + correction(ORDER, a, x, ops)[2]
        # The lower diagonal bound uses x_hi rather than x, by design.
        h += np.diag((1 - ratio) / X[:, 1])
        intervals = v[3:].reshape(-1, 2)
        assert np.all(intervals[:, 0] <= h[J] + 1e-9 * np.maximum(1, abs(h[J])))
        assert np.all(intervals[:, 1] >= h[J] - 1e-9 * np.maximum(1, abs(h[J])))
    return len(rows)


def certify(exe, version, a, low, high, ratio=0.10):
    p = subprocess.run(
        [str(exe)],
        input=encode(version, a, low, high, ratio),
        capture_output=True,
        text=True,
        check=True,
    )
    nums = p.stdout.split()
    ok, boxes, depth, passed, skipped = map(int, nums[:5])
    if ok:
        assert boxes == 2 * (passed + skipped) - 1
    return dict(
        version=version,
        halide=a,
        low=low,
        high=high,
        ideal_fraction=ratio,
        success=ok,
        boxes=boxes,
        depth=depth,
        passed=passed,
        skipped=skipped,
        stop=" ".join(nums[5:]),
    )


def sweep(exe, version):
    for a in HALIDES:
        for low, high in zip(RANGES, RANGES[1:]):
            row = certify(exe, version, a, low, high)
            row["point_checks"] = check(exe, version, a, low, high)
            print(*row.values(), flush=True)
            yield row


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "verify"
        compile_exe(exe)
        for version in os.getenv(
            "DIRECTED_MODES", "published extrapolate alternative"
        ).split():
            save(OUT / f"directed_{version}.csv", sweep(exe, version))
