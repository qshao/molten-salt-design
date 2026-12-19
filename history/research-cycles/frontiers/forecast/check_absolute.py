"""Standalone outward checks on necessary curvature ceilings. No optimizer."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from mpmath import iv
from pathlib import Path
import csv

iv.dps = 48
OUT = Path(__file__).resolve().parents[1] / "results" / "forecast"
I = iv.mpf


def D(x):
    return F(str(x))


def J(x):
    x = F(x)
    return I(x.numerator) / x.denominator


log = iv.log
R = J(D("8.314462618"))
q = J(D("913.15") / D("96.485")) * R


@lru_cache(None)
def interval(L):
    lo = F(0)
    hi = F(1, 2)
    if L == 0:
        return J(hi)
    for _ in range(112):
        a = (lo + hi) / 2
        if 1 / a**2 - 1 / (1 - a) ** 2 > L:
            lo = a
        else:
            hi = a
    return I([J(lo).a, J(hi).b])


def lower(s, L):
    a = interval(L)
    z = J(s)

    def near(y):
        return -log(1 - y) - y * y * (1 / (a * (1 - a)) + J(L) * (a - 2 * y / 3)) / 2

    if z <= a:
        return near(z)
    d = near(a)
    if z <= 1 - a:
        return d
    b = 1 - a
    assert z > b
    return (
        d
        + log(a / (1 - z))
        - (z - b) * (z + b) / (2 * a * b)
        - J(L) * (z - b) ** 2 * (b / 2 + (z - b) / 3)
    )


def minD(z, L, m):
    return (1 - J(m)) * lower(z, L / (1 - m)) - J(m) * log(1 - J(z))


def maxD(z, L, M):
    return -J(M) * log(1 - J(z)) - (J(M) - 1) * lower(z, L / (M - 1))


def pure(k, t):
    coeff = {
        "N": [10847, "156.584", ".00495", "-23.978", -107000],
        "C": [3451, "176.219", ".008872", "-27.372", 0],
        "L": [4420, "197.318", ".016435", "-31.966", 0],
        "LF": [14518, "128.435", ".008709", "-21.494", -265000],
    }
    a, b, c, e, f = [J(D(v)) for v in coeff[k]]
    return a + t * (b + c * t + e * log(t)) + f / t


def find(test, low, high, direction=1):
    # returns a bracket on transition from positive to nonpositive gap
    h = test(low) * direction
    if h < 0:
        return F(0), F(0)
    if test(high) * direction > 0:
        assert high == D(".9999999")
        return high, F(1)
    assert h > 0 and test(high) * direction < 0
    for _ in range(35):
        u = (low + high) / 2
        w = direction * test(u)
        if w > 0:
            low = u
        elif w < 0:
            high = u
        else:
            raise AssertionError
    return low, high


def emit(rows, test, name, high, direction=1, low=0, **params):
    a, b = find(test, F(low), F(high), direction)
    rows.append(dict(parameter=name, lo=float(a), hi=float(b), **params))


def run():
    rows = []
    for f, o, dx in [
        (1, 0, 0),
        (".8", ".07", 0),
        (".8", ".07", ".005"),
        (".8", ".5", ".005"),
        (".8", 1, ".005"),
    ]:
        z = D(".05") - D(dx)
        d = (J(D("1.74")) + J(D(o))) / (J(D(f)) * q)
        emit(rows, lambda L: lower(z, L) - d, "L_emf", 2000, f=f, o=o, dx=dx)
    for pid, px, assay, dt, loss in product(
        [52, 64], [0, 2, 4, 6], [0, ".001", ".005"], [0, 2], [0, 50, 100]
    ):
        i, j = {52: (329, 115), 64: (517, 176)}[pid]
        z = (i - D("236.5") - px) / 1865 - D(assay)
        A = J(1290 - (j - D("19.5") + px) * 500 / 1302 - dt)
        f = (pure("N", A) + loss) / (R * A)
        assert pure("C", A) + loss < 0
        params = dict(id=pid, px=px, dx=assay, dt=dt, loss=loss, T=float(A.mid))
        emit(rows, lambda L: minD(z, L, F(0)) - f, "L_liquidus", 5000, **params)
        for L in (6, 24, 100):
            emit(
                rows,
                lambda m: minD(z, L, m) - f,
                "m",
                D(".9999999"),
                direction=-1,
                L=L,
                **params,
            )
        rows.append(
            dict(parameter="infinite_L_m", hi=float((-f / log(1 - J(z))).b), **params)
        )
    for pid, dx, dt, loss in product(
        [17, 14, 8], [0, ".001", ".005"], [0, 2], [0, 50, 100]
    ):
        x, A, k = {
            17: (".555", "536.15", "L"),
            14: (".455", "661.2", "LF"),
            8: (".595", "579.15", "L"),
        }[pid]
        z = 1 - D(x) + D(dx)
        t = J(D(A) + 10 + dt)
        f = (pure(k, t) - loss) / (R * t)
        for L in [0, 6, 24, 100]:
            params = dict(id=pid, dx=dx, dt=dt, loss=loss, L=L, T=float(t.mid))
            emit(
                rows, lambda M: f - maxD(z, L, M), "M", 6, low=D("1.00000001"), **params
            )
        rows.append(
            dict(
                parameter="infinite_L_M",
                lo=float((-f / log(1 - J(z))).a),
                id=pid,
                dx=dx,
                dt=dt,
                loss=loss,
            )
        )
    with (OUT / "absolute_checked.csv").open("w") as h:
        w = csv.DictWriter(
            h, fieldnames=list(dict.fromkeys(k for a in rows for k in a))
        )
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if "f" in r:
            print(r)
        if (
            r.get("L", 24) == 24
            and r.get("id") in (17, 52, 64)
            and (r["px"] if "px" in r else 0) in (0, 4)
            and (r["dx"], r["dt"], r["loss"]) in [(0, 0, 0), (".005", 2, 100)]
        ):
            print(r)


if __name__ == "__main__":
    run()
