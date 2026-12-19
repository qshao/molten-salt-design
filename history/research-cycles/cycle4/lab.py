"""Shared scoring and analytic derivatives for cycles 4–6."""

from pathlib import Path
import sys
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cycle3"))
from context42 import (
    DATA as DATA,
    IDS as IDS,
    Model,
    ORDER,
    R,
    save,
    read as read,
    tangent,
)
from surfaces import Derivative
from rubidium36 import polar
import physical_screen as ps, shapes, auxiliary
from validate import check

CORE = Model(keep=("radial", "block"))


@lru_cache(None)
def features(s, a):
    d, k, b, A, p, T, H = polar(s, a)
    Tm = (T[0] + T[-1]) / 2
    strain = A[0, -1]
    ind = p[0, -1]
    net = strain - 6 * ind / (1 - (b[0] + b[-1]) / 2)
    return dict(
        A=strain,
        p=ind,
        net=net,
        Tm=Tm,
        spread=(d[1] - d[0]) - (d[-1] - d[1]),
        skew=p[0, 1] - p[1, 2],
        gap=A[0, 1] - A[1, 2],
        strong=ind - R * Tm,
        elastic=strain - (H[0] + H[-1]) / 2,
    )


def simple(name, s, a, t):
    if name == "none":
        return 0, 0, 0, 0
    b = {"iso": 0, "rev": -1}.get(name[:-1], 1)
    z = features(s, a)
    e = {"strain": -z["A"] / 3, "field": -6 * z["p"], "net": z["net"]}.get(
        name[:-1], -8700.0
    )
    assert name in C4 or name == "stackS"
    return (e * t / 627.15, 0, 0, b) if name.endswith("S") else (e, e, 0, b)


C4 = ["isoH", "revH", "smallH", "isoS", "revS", "smallS", "strainH", "fieldH", "netH"]


@lru_cache(None)
def indices(s):
    return [
        (np.array(c), "".join(s[j] for j in c)) for c in combinations(range(len(s)), 3)
    ]


@dataclass(frozen=True)
class Law:
    name: str
    fn: object = simple
    base: object = CORE

    def state(self, s, a, x, t):
        if s != "".join(sorted(s, key=ORDER.index)):
            v = np.argsort([ORDER.index(i) for i in s])
            w = np.argsort(v)
            z = self.state("".join(s[i] for i in v), a, x[v], t)
            return Derivative(z.g, z.v[w], z.h[np.ix_(w, w)], z.enthalpy, z.cp)
        z = self.base.state(s, a, x, t)
        if len(s) < 3:
            return z
        g, H, C = 0.0, 0.0, 0.0
        v = np.zeros(len(x))
        h = np.zeros((len(x), len(x)))
        for ix, tri in indices(s):
            e, u, c, b = self.fn(self.name, tri, a, t)
            y = x[ix]
            i, j, k = y
            p = i * j * k
            dv = np.array([j * k, i * k, i * j])
            dd = np.array([[0, k, j], [k, 0, i], [j, i, 0]])
            w = 1 + b * (i - k)
            r = np.array([b, 0, -b])
            g += p * w * e
            H += p * w * u
            C += p * w * c
            v[ix] += e * (w * dv + p * r)
            h[np.ix_(ix, ix)] += e * (dd * w + np.outer(dv, r) + np.outer(r, dv))
        return z + Derivative(g, v, h, H, C)

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


def four():
    return {
        **ps.controls(),
        "core": Law("none"),
        **{n: Law(n) for n in C4},
        "stackS": Law("stackS", base=Model()),
    }


def score(models, out):
    ps.OUT = auxiliary.OUT = out
    ps.summarize(models, "")
    ps.screen(models, "")
    auxiliary.pressures(models, "")


def curves(models, out):
    shapes.OUT = out
    shapes.run(models, "")


def tests(models, out):
    rows = []
    checks = []
    for name, m in models.items():
        rng = np.random.default_rng(4318)
        for a in ("F", "Cl"):
            vals = []
            limits = []
            perm = []
            binary = []
            for n in range(2, 6):
                for cs in combinations(ORDER, n):
                    s = "".join(cs)
                    for T in (450.0, 750.0, 1100.0, 1500.0):
                        for x in [
                            np.ones(n) / n,
                            rng.dirichlet(np.full(n, 0.4)),
                            rng.dirichlet(np.full(n, 2.0)),
                        ]:
                            p = m.state(s, a, x, T)
                            V = tangent(x)
                            vals.append(
                                (
                                    1 + np.linalg.eigvalsh(V.T @ p.h @ V)[0] / (R * T),
                                    s,
                                    T,
                                    " ".join("%.8g" % v for v in x),
                                )
                            )
                            if n == 2 and name != "SP":
                                binary.append(
                                    max(abs(p.mu(x) - Model().state(s, a, x, T).mu(x)))
                                )
                        if T == 750.0:
                            if name not in ps.controls():
                                q = m.state(s[::-1], a, x[::-1], T)
                                perm.append(max(abs(q.mu(x[::-1])[::-1] - p.mu(x))))
                            for j in range(n):
                                xx = np.delete(x, j)
                                xx /= xx.sum()
                                y = np.insert(xx * (1 - 1e-10), j, 1e-10)
                                short = s[:j] + s[j + 1 :]
                                target = (
                                    m.state(short, a, xx, T).mu(xx)
                                    if n > 2
                                    else np.zeros(1)
                                )
                                limits.append(
                                    max(
                                        abs(
                                            np.delete(m.state(s, a, y, T).mu(y), j)
                                            - target
                                        )
                                    )
                                )
                        if n > 2 and T in [750.0, 1100.0]:
                            checks.append(check(len(checks), s, a, x, T, name, m, rng))
            r, s, T, x = min(vals)
            rows.append(
                dict(
                    model=name,
                    a=a,
                    n=len(vals),
                    negative=sum(z[0] <= 0 for z in vals),
                    lowest=r,
                    system=s,
                    T=T,
                    x=x,
                    face_Jmol=max(limits),
                    permutation_Jmol=max(perm, default=""),
                    binary_Jmol=max(binary, default=""),
                )
            )
            assert max(limits) < 0.002 and max(perm + binary, default=0.0) < 1e-6
    save(out / "stability.csv", rows)
    save(out / "derivatives.csv", checks)


def run(models, out):
    if "curves" in sys.argv:
        curves(models, out)
    elif "tests" in sys.argv:
        tests(models, out)
    else:
        score(models, out)


if __name__ == "__main__":
    run(four(), HERE / "results")
