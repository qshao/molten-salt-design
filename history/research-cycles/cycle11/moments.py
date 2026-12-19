"""Reconstruct binary coefficients from endpoint and midpoint integrals."""

from pathlib import Path
import sys

HERE11 = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE11.parent / "cycle10"))
from response import ROOT
from common import (
    CORE,
    DATA,
    IDS,
    Model,
    R,
    ps,
    save,
    read,
    np,
    Canonical,
    term,
    local_pairs,
    select,
    decompose,
    lru_cache,
    evaluate,
    extra,
    test,
    errors,
    cv,
)
from surfaces import empirical, interaction, poly
from context42 import matrices, C1
from rubidium36 import polar

OUT = HERE11 / "results"
KEYS = [("LR", "F"), ("LC", "Cl"), ("NK", "F"), ("NR", "Cl"), ("NC", "F")]
from dataclasses import dataclass


@lru_cache(None)
def constants(s, a):
    d, k, eta, *_ = interaction(s, a, 1000.0)
    C = matrices(C1, s, a)
    radial = 0.5 * eta * k[0] * k[1] * (d[1] - d[0]) ** 2
    u = np.array([0.0, 1.0, 0.5])
    fixed = radial / (k[1] + u * (k[0] - k[1])) + C[1, 0] + u * (C[0, 1] - C[1, 0])
    return fixed, polar(s, a)[-2].mean()


@lru_cache(50000)
def raw(s, a, t, src):
    if src == "S":
        h, d = empirical(s, a)
        v = np.array([[poly(z, u)[0] for u in (0.0, 1.0, 0.5)] for z in (h, d)])
        return np.stack((v[0] - t * v[1], v[0], np.zeros(3)))
    fixed, T = constants(s, a)
    if src == "A":
        G, H, cp = raw(s, a, T, "M")
        return np.stack((H + t / T * (G - H), H, np.zeros(3)))
    *_, G, H, cp = interaction(s, a, t)
    return np.stack((G[0, 1] + fixed, H[0, 1] + fixed, np.full(3, cp[0, 1])))


def coef(s, a, t, kind):
    L, J, mid = raw(s, a, t, kind[0]).T
    b = 4 * (mid - (L + J) / 2) if kind[-1] == "3" else 0 * mid
    return np.stack([L, J - L + b, -b], axis=1)


def replace(x, i, j, key, t, kind):
    u = (1 + x[i] - x[j]) / 2
    G, H, cp = coef(*key, t, kind)
    return term(x, i, j, poly(G, u), poly(H, u)[0], poly(cp, u)[0])


@dataclass(frozen=True)
class Moment(Canonical):
    key: object
    kind: str
    parent: object = Model()

    def affected(self, s, a):
        if self.key is None:
            return True
        p, h = self.key
        return a == h and all(c in s for c in p)

    def calc(self, s, a, x, t):
        pieces = decompose(s, a, x, t)
        z = select(x, pieces, self.parent.swap, self.parent.keep)
        for i, j, key in local_pairs(s, a):
            if self.key and self.key != key:
                continue
            z = z + (replace(x, i, j, key, t, self.kind) - pieces[0][key])
        return z


def eleven():
    ms = {**ps.controls()}
    for key in KEYS:
        for kind in ["M2", "M3", "A2", "A3", "S2", "S3"]:
            ms["_".join((*key, kind))] = Moment(key, kind)
    for k in ["M2", "M3", "A2", "A3"]:
        ms["core_" + k] = Moment(None, k, CORE)
    return ms


def verify():
    from numpy.polynomial import Polynomial as P

    rows = []
    errors0 = []
    for s, a in KEYS:
        T = constants(s, a)[1]
        for k in ("M2", "M3", "S2", "S3", "A2", "A3"):
            source = ps.controls()["SP" if k[0] == "S" else "study38"]
            for t in [450.0, 700.0, T, 1100.0, 1500.0]:
                G = coef(s, a, t, k)[0]
                x = P([0, 1])
                g = x * (1 - x) * P(G)
                gam = 1 + x * (1 - x) * g.deriv(2) / (R * t)
                pts = [0.0, 1.0] + [
                    z.real
                    for z in gam.deriv().roots()
                    if abs(z.imag) < 1e-8 and 0 < z.real < 1
                ]
                moment = raw(s, a, t, k[0])[0]
                assert (
                    abs(g.deriv()(0) - moment[0]) < 1e-6
                    and abs(g.deriv()(1) + moment[1]) < 1e-6
                )
                if k.endswith("3"):
                    assert abs(4 * g(0.5) - moment[2]) < 1e-6
                if k == "S3":
                    assert np.allclose(
                        G,
                        np.array(empirical(s, a)[0]) - t * np.array(empirical(s, a)[1]),
                        atol=1e-6,
                    )
                rows.append(
                    dict(
                        system=s + "-" + a,
                        kind=k,
                        T=t,
                        min_gamma=min(gam(z) for z in pts),
                        max_gamma=max(gam(z) for z in pts),
                        m1=moment[0],
                        m2=moment[1],
                        mid_E=g(0.5),
                    )
                )
            for i in IDS:
                q = DATA[i]
                if (q.s, q.a) != (s, a):
                    continue
                x = np.array(q.x)
                z = replace(x, 0, 1, (s, a), q.t, k) - source.state(s, a, x, q.t)
                errors0.append(
                    dict(
                        system=s + "-" + a,
                        kind=k,
                        id=i,
                        dmu1=z.mu(x)[0],
                        dmu2=z.mu(x)[1],
                        dH=z.enthalpy,
                        dCp=z.cp,
                    )
                )
    save(OUT / "gamma.csv", rows)
    save(OUT / "projection.csv", errors0)


def cross(ms):
    from context42 import upper
    from curvature import Curve

    marks = read(ROOT / "cycle2/results/archive_marks.csv")
    points = read(ROOT / "cycle3/results/chloride_caloric.csv")
    archive = []
    cal = []
    for name, m in {**ms, "LR_F_SL": Curve(("LR", "F"), "SL")}.items():
        if name in ps.controls() or m.affected("LR", "F"):
            for r in marks:
                if r["side"] != "upper":
                    continue
                u = float(r["x_read"])
                t, k = upper(m, "LR", "F", np.array([u, 1 - u]))
                archive.append(
                    dict(
                        model=name,
                        source=r["source"],
                        x=u,
                        t=t,
                        phase=k,
                        err_K=t - float(r["T_K"]),
                    )
                )
        if name in ps.controls() or m.affected("NR", "Cl"):
            for r in points:
                if r["model"] != "38":
                    continue
                u = float(r["x_Rb"])
                t = float(r["T"])
                x = np.array([1 - u, u])
                z = m.state("NR", "Cl", x, t)
                value = (
                    z.enthalpy
                    if r["quantity"] == "heat"
                    else (1 - u) * np.exp(z.mu(x)[0] / (R * t))
                )
                cal.append(
                    dict(
                        model=name,
                        quantity=r["quantity"],
                        x_Rb=u,
                        T=t,
                        value=value,
                        error=value - float(r["obs"]),
                        pixel4=r["d4"],
                    )
                )
    save(OUT / "archive.csv", archive)
    save(OUT / "chloride.csv", cal)


if __name__ == "__main__":
    ms = eleven()
    if "tests" in sys.argv:
        test(ms, OUT)
    elif "curves" in sys.argv:
        extra(
            {
                k: ms[k]
                for k in [
                    "study38",
                    "SP",
                    "NK_F_M3",
                    "NK_F_S2",
                    "NC_F_M3",
                    "core_M2",
                    "core_M3",
                    "core_A3",
                ]
            },
            OUT,
        )
    else:
        verify()
        cross(ms)
        evaluate(ms, OUT)
        cv({k: v for k, v in errors(OUT).items() if not k.startswith("NC_F")}, OUT)
