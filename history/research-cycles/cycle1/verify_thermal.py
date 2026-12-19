"""Independent replay of affine-in-temperature Gibbs exclusions.

Cancel the constant and temperature coefficients directly rather than
interpolating between the two stability probes used when finding the weights.
"""

from itertools import groupby
from fractions import Fraction as Q
from math import comb
from verify_branch import (
    A,
    B,
    U,
    T,
    num,
    vec,
    drive,
    direction,
    monomials,
    continuous,
    CUT,
    K,
)
from context40 import R, OUT, read, save


def replay(key, g):
    test, phase, y = key
    r0 = g[0]
    n = int(r0["degree"])
    lo, hi = int(r0["low"]), int(r0["high"])
    a = Q(r0["alpha"])
    assert 0 <= a < 1 and lo < U < T < hi
    c = [Q(0)] * comb(n - 1, 2)
    h = c.copy()
    z = num(0)
    for j, r in enumerate(g):
        x, u = vec(r["x"]), vec(r["d"])
        t, w = Q(r["T"]), Q(r["weight"])
        assert lo <= t <= hi
        kind = r["kind"]
        v = monomials(n, x, u, kind == "curve")
        c = [q + w * b for q, b in zip(c, v)]
        h = [q + t * w * b for q, b in zip(h, v)]
        if j == len(g) - 1:
            assert w == -1 and kind == "target" and t == T and x == B and u == vec(y)
            val = drive(x, u, t, phase)
        else:
            assert w > 0 and kind in ("upper", "curve")
            if kind == "curve":
                val = direction(x, u, t, True) + num(
                    a * t * sum(p * p / q for p, q in zip(u, x))
                ) * num(R)
            else:
                assert t in [U, T] and x == A and r["label"].startswith("15_")
                val = drive(x, u, t, r["label"].split("_")[1])
        assert abs(val - num(r["value"])) < num(1e-6)
        z -= num(w) * val
    assert not any(c) and not any(h) and abs(z - num(r0["bound"])) < num(1e-6) and z < 0
    return z


def check(basename="thermal"):
    by = {}
    for key, g in groupby(
        read(OUT / (basename + "_support.csv")),
        lambda r: (r["test"], r["phase"], r["endpoint"]),
    ):
        test, k, y = key
        z = by.setdefault(test, {}).setdefault(k, {})
        assert vec(y) not in z
        z[vec(y)] = replay(key, list(g))
    results = []
    for test, phases in by.items():
        assert set(phases) == set(K) | set(CUT)
        caps = {k: continuous(v, k) for k, v in phases.items()}
        assert all(v < -num(1e-5) for v in caps.values())
        bounds = {k: float(v.b) for k, v in caps.items()}
        results.append(
            dict(
                test=test,
                **bounds,
                max_drive_Jmol=max(bounds.values()),
                max_interval_width_Jmol=max(float(v.delta) for v in caps.values()),
            )
        )
    assert set(by) == {
        q["test"] for q in read(OUT / (basename + "_limits.csv")) if int(q["excluded"])
    }
    print(
        "Independent two-surface exclusions",
        save(OUT / (basename + "_verified.csv"), results),
    )


if __name__ == "__main__":
    check()
