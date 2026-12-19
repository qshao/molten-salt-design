"""One entropy coefficient for a mixed local coordination environment."""

from math import factorial

import numpy as np
from scipy.optimize import brentq, root

from base import OUT, TE, E, R, p, read, save
from contact import amplitude, calibrate
from orient import fit, model
from ternary import Mixture


def powers(d):
    for i in range(1, d - 1):
        for j in range(1, d - i):
            yield (i, j, d - i - j)


def multi(n):
    return factorial(sum(n)) / np.prod([factorial(k) for k in n])


def probability(x, n):
    return multi(n) * np.prod(x**n)


def grad(x, n):
    return probability(x, n) * (np.asarray(n) / x + 1 - sum(n))


class Motif(Mixture):
    def __init__(self, f, eta, n):
        super().__init__(f, eta)
        self.n = n
        self.lam = 0.0

    def mu(self, x, t, anchor=False):
        return super().mu(x, t, False) + (self.lam * grad(np.asarray(x), self.n) if anchor else 0.0)

    def values(self, x, t, anchor=False):
        out = super().values(x, t, False)
        if anchor:
            out[0] += R * t * self.lam * probability(np.asarray(x), self.n)
        return out

    def liquidus(self, x, anchor=True):
        return brentq(lambda t: max(self.drive(x, t, anchor)), 620.0, 1200.0)

    def tune(self):
        def calc(v):
            a, b, self.lam = v
            return self.drive(np.array([a, b, 1 - a - b]), TE, True)

        start = self.eutectic(False)[0]
        result = root(calc, [start[0], start[1], -0.02 / probability(start, self.n)])
        if not result.success or max(abs(result.fun)) > 1.0e-7:
            return None
        self.lam = result.x[2]
        x, t, h = self.eutectic(True)
        assert abs(t - TE) < 1.0e-5
        vals, metrics = p.scores(self, True)
        return [self.lam, *x, h, self.liquidus(p.ANL), *metrics, *vals]


from functools import lru_cache
from multiprocessing import Pool

from base import COLD, CP, DS, SE, TB, vib
from contact import power
from fusion_bound import ERR, MEAS
from network import spin

ETA = 2 * np.arctanh(calibrate()) / np.log(4.1 / 3)
MAIN = (1, 1, 3)


def cal(name):
    if name == "rotor":
        return model(0, *fit(0)[0])[0]
    return amplitude(name)


def trial(r):
    name = r.get("name", "rotor")
    dh = float(r["shift"])
    if name == "inverse":
        f = power(float(r["hot"]), dh)
    elif name == "rotor":
        f = model(0, float(r["h"]), float(r["J"]), dh=dh)[0]
    else:
        h, j = float(r["h"]), float(r["J"])
        z, k = (8, 1) if name == "tree8" else (0, 2)

        def value(t):
            return np.array(spin(z, h, j, t)[:3]) + vib(t, "V51", k)

        static = H0 + dh - value(1176)[1]

        @lru_cache(maxsize=512)
        def f(t):
            return value(t) + [static, static, 0.0]

    assert abs(f(TB)[0] - GB) < 0.0005
    o = Motif(f, ETA, MAIN)
    res = o.tune()
    assert res is not None
    residual = p.f.terms(E)[:, 2:5] @ o.B
    sizes = E * (residual / (E @ residual) + 4)
    return [name, r["i"], r["j"], *sizes, float(r["direct"]), float(r["pooled"]), *res]


from base import GB, H0

FIELDS = "lambda_ xLi xNa xK fusion ANL db_rms db_max g124 g135 g137 g147 g171 g172 g200"


def run():
    rows = []
    for name in ("inverse", "rotor", "tree8", "mean"):
        f = cal(name)
        for d in range(3, 7):
            for n in powers(d):
                m = Motif(f, ETA, n)
                val = m.tune()
                rows.append(
                    [
                        name,
                        *n,
                        "ok" if val is not None else "unresolved",
                        *(val if val is not None else [np.nan] * 15),
                    ]
                )
    save("motifs", "model Li Na K status " + FIELDS, rows)
    data = [r for r in read("rotors") if r["z"] == "0"] + [
        r for r in read("stress") if r["name"] in ["mean", "tree8", "inverse"]
    ]
    with Pool(6) as pool:
        values = pool.map(trial, data, chunksize=8)
    save(
        "motif_grid",
        "model i j effective_Li effective_Na effective_K direct pooled " + FIELDS,
        values,
    )
    dat = np.genfromtxt(
        OUT / "motif_grid.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    out = []
    for name in ("inverse", "rotor", "tree8", "mean"):
        v = dat[dat["model"] == name]
        center = v[(v["i"] == 10) & (v["j"] == 10)]
        cp = (abs(v["direct"] - CP) <= SE) & (abs(v["pooled"] - COLD) <= DS)
        fus = abs(v["fusion"] - MEAS) <= ERR
        end = abs(v["ANL"] - 749.05) <= 2.10
        print(name, "mean", *[round(float(center[k][0]), 5) for k in FIELDS.split()[:8]])
        print(
            name,
            "range",
            *[
                np.round([min(v[k]), max(v[k])], 4)
                for k in ("lambda_", "xLi", "xNa", "xK", "fusion", "ANL", "db_rms", "db_max")
            ],
            sum(fus),
            sum(end),
            sum(fus & end & cp),
        )
        for field in ("effective_Li", "effective_Na", "effective_K", *FIELDS.split()[:8]):
            out.append(
                [
                    name,
                    field,
                    *center[field],
                    min(v[field]),
                    max(v[field]),
                    sum(fus),
                    sum(end),
                    sum(fus & end & cp),
                ]
            )
    save("motif_ranges", "model field center low high ok_fusion ok_ANL joint", out)
    print("limits", min(dat["lambda_"]), max(dat["lambda_"]))


if __name__ == "__main__":
    run()
