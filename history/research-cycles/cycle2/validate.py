"""Closure, label invariance and numerical derivatives of the scalar Gibbs model."""

from itertools import combinations
import numpy as np
from context41 import ORDER, R, MODEL, sp, DATA, IDS, base_H, correction, OPS, save, OUT
from surfaces import local_pairs, decompose, variants
from rubidium36 import mixed, assessment
from compatible36 import potential
from fullbound36 import C1


def check(i, s, a, x, t, tag, m, rng):
    p = m.state(s, a, x, t)
    mu = p.mu(x)
    assert abs(mu @ x - p.g) < 1e-8
    v = rng.normal(size=len(x))
    v -= v.mean()
    v /= np.linalg.norm(v)

    def state(q=0, h=0):
        return m.state(s, a, x + q * v, t + h)

    h = min(1e-6, 0.1 * min(x))
    plus = state(h)
    minus = state(-h)
    grad = (plus.g - minus.g) / (2 * h)
    dmu = (plus.mu(x + h * v) - minus.mu(x - h * v)) / (2 * h)
    exact = p.h @ v
    exact -= x @ exact
    step = 0.05
    eplus = state(h=step)
    eminus = state(h=-step)
    u = p.g - t * (eplus.g - eminus.g) / (2 * step)
    c = (eplus.enthalpy - eminus.enthalpy) / (2 * step)
    d = dict(
        grad=abs(grad - mu @ v),
        euler=abs(mu @ x - p.g),
        gd=abs(dmu @ x),
        projected_H=max(abs(dmu - exact)),
        enthalpy=abs(u - p.enthalpy),
        Cp=abs(c - p.cp),
    )
    assert d["grad"] < 0.002 and d["projected_H"] < 0.005 and d["gd"] < 0.001, (
        s,
        a,
        x,
        t,
        tag,
        d,
    )
    assert d["enthalpy"] < 0.001 and d["Cp"] < 0.0002
    return dict(test=i, model=tag, s=s, a=a, T=t, **d)


def run():
    rng = np.random.default_rng(20261218)
    models = variants()
    records = []
    closure = []
    for i in IDS:
        q = DATA[i]
        s, a, x, t = q.s, q.a, np.array(q.x), q.t
        p = models["study38"].state(s, a, x, t)
        z = models["SP"].state(s, a, x, t)
        H = base_H(s, a, x, t, "V12") + correction(s, a, x, OPS)[2]
        D = np.eye(len(x))[:-1] - np.eye(len(x))[-1]
        raw = mixed(s, a, x, t, "S")
        spraw = assessment(s, a, x, t)
        c1 = potential(C1, s, a, x)[1]
        v = dict(
            id=i,
            mu=max(abs(p.mu(x) + R * t * np.log(x) - MODEL(s, a, x, t))),
            H=max(abs((D @ (p.h - R * t * H) @ D.T).ravel())),
            Hex=abs(p.enthalpy - raw[2] - c1),
            Cpex=abs(p.cp - raw[3]),
            SP_mu=max(abs(z.mu(x) + R * t * np.log(x) - sp(s, a, x, t))),
            SP_h=abs(z.enthalpy - spraw[2]),
            SP_cp=abs(z.cp),
        )
        assert max(q for k, q in v.items() if k != "id") < 1e-6, v
        closure.append(v)
    for a in ("F", "Cl"):
        for size in range(2, 6):
            for c in combinations(ORDER, size):
                s = "".join(c)
                for j in range(3):
                    x = rng.dirichlet(np.full(size, 1.3))
                    t = rng.uniform(470, 1490)
                    pair = local_pairs(s, a)[j % len(local_pairs(s, a))][2]
                    for name in [
                        "study38",
                        "SP",
                        "pair38",
                        "SPplus",
                        "replace_" + "-".join(pair),
                    ]:
                        records.append(
                            check(len(records), s, a, x, t, name, models[name], rng)
                        )
                    if size == 2:
                        _, _, res = decompose(s, a, x, t)
                        for val in res.values():
                            assert (
                                max(abs(val.mu(x))) < 1e-7 and abs(val.enthalpy) < 1e-7
                            )
        # Restrict the five salt surface to subsets. Zero feeds use a limit
        # since evaluation of ideal chemical potentials requires positive x.
        for size in [2, 3, 4]:
            for c in combinations(ORDER, size):
                s = "".join(c)
                ids = [ORDER.index(i) for i in s]
                x = rng.dirichlet(np.full(size, 2.0))
                t = 1000.0
                b = np.full(5, 1e-12)
                b[ids] = x * (1 - (5 - size) * 1e-12)
                for name, m in models.items():
                    mu = m.state(s, a, x, t).mu(x)
                    my = m.state(ORDER, a, b, t).mu(b)[ids]
                    assert max(abs(mu - my)) < 0.001, (s, a, name, mu, my)
    save(OUT / "derivatives.csv", records)
    save(OUT / "closure.csv", closure)
    for table in [closure, records]:
        print(
            len(table),
            {
                k: float(max(q[k] for q in table))
                for k in table[0]
                if k not in ("id", "test", "model", "s", "a", "T")
            },
        )


if __name__ == "__main__":
    run()
