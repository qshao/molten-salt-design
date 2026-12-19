"""Conditional lower bound on any correction to the inherited liquid potentials."""

import numpy as np
import pandas as pd
from scipy.optimize import root
from base import MODELS, N, R, OUT
from interval import I, IR, temp, log, dot, mix, down, up, minus, dec
from invariant_bound import plane, assumed


def sp(z, t):
    a, b, c = z
    return (
        IR * t * dot(z, list(map(log, z)))
        + a * b * (-355 + t * I("2.541"))
        + b * c * 2028
        + a * c * (955 + 2718 * (1 + a - c) / 2)
    )


def cost(model, t, z):
    g = IR * t * dot(z, mix(N, z, t)) if model == "study38" else sp(z, t)
    return IR * t * dot(z, plane(15, t)) - g


def recipe(model, T):
    def goal(a):
        x = np.r_[a[0], a[1], 1 - a[0] - a[1]]
        t = a[2]
        p = plane(15, dec(t))
        d = MODELS[model](N, "F", x, t) - np.array([float(z.mid) for z in p]) * R * t
        return d

    r = root(goal, [0.21, 0.32, T], tol=1e-12)
    assert max(abs(goal(r.x))) < 1e-6
    return np.r_[r.x[:2], 1 - r.x[:2].sum()], r.x[2]


def run():
    z = list(map(I, [".209", ".323", ".468"]))
    x = np.array([float(u.mid) for u in z])
    roots = []
    for model in MODELS:
        y, T = recipe(model, 840.0)
        roots.append(dict(model=model, T=T, Na=y[0], K=y[1], Cs=y[2]))
    values = []
    for i, name, t, x0 in assumed():
        if i != 15:
            continue
        for model in MODELS:
            for delta in [-10, 0, 10]:
                a = t + delta
                expected = x @ (
                    np.array([float(z.mid) for z in plane(15, a)]) * R * float(a.mid)
                    - MODELS[model](N, "F", x, float(a.mid))
                )
                assert abs(expected - down(cost(model, a, z))) < 1e-7
            # For the narrow 10 J margin, first enclose 0.5 K then 2 K
            # with finer subdivisions, before the rest of the full interval.
            bounds = [(0, 1, 1 / 32), (1, 4, 1 / 8), (4, 20, 1 / 4)]
            spans = []
            for a, b, h in bounds:
                for u in np.arange(a, b, h):
                    spans.append(
                        down(cost(model, t - 10 + I([float(u), float(u + h)]), z))
                    )
            vals = [down(cost(model, t + dt, z)) for dt in (-10, 0, 10)]
            values.append(
                dict(
                    source=name,
                    model=model,
                    full_minimum=min(spans),
                    lo=vals[0],
                    nominal=vals[1],
                    hi=vals[2],
                    cells=len(spans),
                )
            )
    df = pd.DataFrame(values)
    print(df.round(4).to_string(index=False))
    df.to_csv(OUT / "parent_sign.csv", index=False)
    pd.DataFrame(roots).to_csv(OUT / "parent_invariants.csv", index=False)


if __name__ == "__main__":
    run()
