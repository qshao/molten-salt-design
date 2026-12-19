"""One-sided forecasts using a lower bound on the dry face gap, no liquid fit."""

from pathlib import Path
from functools import lru_cache
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "theory"))
from interval import OUT, I, IR, log, exp, dec, down, up, standards, f, DATA
from rubidium36 import FUSION, drives

# Lower temperatures are either the bottom of the acceptance interval or a
# separately named scenario. The 644 C report is weak as a parent constraint.
CASE = {"Holm": 940.15, "ORNL": 948.15, "early": 917.15}
PATH = OUT / "scarce"
PATH.mkdir(exist_ok=True)

coeff = (standards("NK")[0], list(map(f, FUSION["F"])))


def delta(T):
    return [
        (h / T + b + c * T + e * log(T) + g / T**2) / IR for _, h, b, c, e, g in coeff
    ]


def latent(T):
    return [h - c * T * T - e * T + 2 * g / T for _, h, b, c, e, g in coeff]


def qualify():
    assert DATA[524].s == "NKR" and DATA[524].t == 894.15
    assert DATA[507].s == "NR" and DATA[507].t == CASE["Holm"]
    for t in range(670, 959):
        y = latent(I([t, t + 1]))
        assert min(y) > 20800
        d = drives("NR", "F", np.zeros(2), float(t))
        assert (
            max(
                abs(float(v.mid) - d[k] / (float(IR) * t))
                for v, k in zip(delta(I(t)), "NR")
            )
            < 1e-12
        )


@lru_cache(None)
def gap(u, t, B):
    T = dec(t)
    U = dec(u)
    assert 670 <= t <= u <= 959
    return tuple(a - b - B * (1 / T - 1 / U) / IR for a, b in zip(delta(T), delta(U)))


def amount(phi, z, b=1):
    assert phi > 0
    return 1 / z - b / (exp(b * phi) - 1)


def threshold(n, z, b=1):
    return log(1 + b * z / (1 - n * z)) / b


def limit(u, B, z, n, b=1):
    assert 0 < z and n * z < 1 and n >= b
    bound = threshold(n, z, b)
    lo, hi = 67000, int(round(u * 100))
    if not min(gap(u, lo / 100, B)) > bound:
        return np.nan
    while hi - lo > 1:
        j = (hi + lo) // 2
        if min(gap(u, j / 100, B)) > bound:
            lo = j
        else:
            hi = j
    assert min(gap(u, lo / 100, B)) > bound and min(gap(u, hi / 100, B)) < bound
    return lo / 100


def table():
    qualify()
    res = []
    forecast = []
    for name, t in CASE.items():
        for wid in (10, 0):
            u = round(t - wid, 2)
            for B in [0, 1000, 5000, 10000]:
                for assay in [0, 5, 10]:
                    z = I(50 + assay) / 1000
                    p = gap(u, 904.15, B)
                    phi = min(p)
                    assert phi > 0
                    lower = amount(phi, z)
                    n = max(0, int(np.floor(down(lower))))
                    if n:
                        assert n < lower
                    fixed = [
                        j
                        for j in range(1, 20)
                        if j * z < 1 and threshold(j, z, j) < phi
                    ]
                    entry = dict(
                        source=name,
                        allow_K=wid,
                        T_min_K=u,
                        B_Jmol=B,
                        assay_per_mille=assay,
                        z_max=(50 + assay) / 1000,
                        Na_lower=down(p[0]),
                        Rb_lower=down(p[1]),
                        bound=down(lower),
                        excluded_through=n,
                        equal_excluded_through=max(fixed, default=0),
                    )
                    res.append(entry)
                    for n in (1, 2, 4, 6, 8, 10, 12, 14, 16):
                        if n * z >= 1:
                            continue
                        for b in set((1, n)):
                            k = limit(u, B, z, n, b)
                            forecast.append(
                                dict(
                                    source=name,
                                    allow_K=wid,
                                    T_min_K=u,
                                    B_Jmol=B,
                                    assay_per_mille=assay,
                                    cap=n,
                                    min_size=b,
                                    required_gap=up(threshold(n, z, b)),
                                    T_lower=k,
                                    excludes=bool(k >= 904.15),
                                )
                            )
    pd.DataFrame(res).to_csv(PATH / "bounds.csv", index=False)
    pd.DataFrame(forecast).to_csv(PATH / "forecasts.csv", index=False)
    f0 = pd.DataFrame(res)
    print(f0.query("B_Jmol==5000").to_string(index=False))


if __name__ == "__main__":
    table()
