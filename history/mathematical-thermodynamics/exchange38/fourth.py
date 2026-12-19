"""One neutral additional local state on a four-distinct-ion encounter."""

import numpy as np
from core import (
    DATA,
    R,
    law,
    base_H,
    tangent,
    correction,
    upper,
    save,
    read,
    PRIOR,
)
from route import selected
from guard import grid


def motif(x, scale=1, avoid=0, power=0):
    # A fourth-order encounter, with optional exclusion of an ion on subsequent draws.
    if len(x) != 4:
        return np.zeros(len(x)), 0.0, np.zeros((len(x), len(x)))
    # Factor into univariate polynomials to include exact faces and vertices.
    y = x.copy()
    dy = np.ones(4)
    d2y = np.zeros(4)
    if power:
        t = x[avoid]
        y[avoid] = t * (1 - t) ** power
        dy[avoid] = (1 - t) ** power - power * t * (1 - t) ** (power - 1)
        d2y[avoid] = -2 * power * (1 - t) ** (power - 1)
        if power > 1:
            d2y[avoid] += power * (power - 1) * t * (1 - t) ** (power - 2)
    c = 24 * scale
    z = c * y.prod()
    dz = np.empty(4)
    d2z = np.empty((4, 4))
    for i in range(4):
        others = [j for j in range(4) if i != j]
        rest = c * y[others].prod()
        dz[i] = rest * dy[i]
        d2z[i, i] = rest * d2y[i]
        for j in range(i):
            k, last = [r for r in others if r != j]
            d2z[i, j] = d2z[j, i] = c * dy[i] * dy[j] * y[k] * y[last]
    f = -np.log1p(z)
    grad = -dz / (1 + z)
    hess = -d2z / (1 + z) + np.outer(grad, grad)
    return grad + f - grad @ x, f, hess


def run():
    pure = next(
        r
        for r in read(PRIOR.parent / "overlap36/results/pressure.csv")
        if r["ref"] == "piecewise" and r["multiplier"] == "2"
    )
    schemes = [
        ("none", 0, 0, 0),
        ("full", 1, 0, 0),
        ("third", 1 / 3, 0, 0),
        ("half", 0.5, 0, 0),
        ("sixth", 1 / 6, 0, 0),
        ("double", 2, 0, 0),
    ]
    for k in range(4):
        for n in [1, 2, 3, 4, 6]:
            schemes.append((f"exclude{k}_{n}", 1, k, n))
            if n < 4:
                schemes.append((f"equal{k}_{n}", (4 / 3) ** n, k, n))
    rows = []
    curves = []
    guards = []
    parents = ["bridge", "bridge4", "annealed", "entropy", "Study37"]
    for s, a in [("LNKC", "F"), ("LNKR", "Cl")]:
        xs = grid(s, a)
        # Include asymmetric dilute limits and random compositions near the faces.
        rng = np.random.default_rng(38)
        xs.extend(rng.dirichlet(np.full(4, 0.45), 250))
        xs = [x for x in xs if min(x) > 1.0e-8]
        D = np.stack([tangent(x) for x in xs])
        H = np.array(
            [
                [base_H(s, a, x, t, "V12") for x in xs]
                for t in [450.0, 600.0, 750.0, 900.0, 1200.0, 1500.0]
            ]
        )
        for nm in parents:
            parent, ops = selected()[nm]
            assert parent == "V12"
            main = H + np.array([correction(s, a, x, ops)[2] for x in xs])
            for label, scale, k, n in schemes:
                inc = np.array([motif(x, scale, k, n)[2] for x in xs])
                eig = 1 + np.linalg.eigvalsh(D.transpose(0, 2, 1) @ (main + inc) @ D)
                guards.append(
                    dict(
                        s=s, a=a, name=nm, rule=label, low=eig.min(), n=len(xs) * len(H)
                    )
                )
    for nm in parents:
        p, d = selected()[nm]
        model = law(p, d)
        for label, scale, k, n in schemes:

            def mu(s, a, x, t):
                return model(s, a, x, t) + R * t * motif(x, scale, k, n)[0]

            x = np.r_[np.array(DATA[12].x) * 0.957, 0.043]
            ac = np.exp(mu("LNKC", "F", x, 900)[-1] / (R * 900))
            pp = float(pure["P1"]) * ac + 2 * float(pure["P2"]) * ac**2
            res = []
            for i in (768, 19, 520):
                q = DATA[i]
                t, phase = upper(mu, q.s, q.a, np.array(q.x))
                res.append(t - q.t)
            a, b, c = res
            rows.append(
                dict(
                    name=nm,
                    rule=label,
                    strength=scale,
                    exclude=k,
                    repeats=n,
                    activity=ac,
                    pressure=pp,
                    pressure_widths=(pp - 0.52) / 0.018,
                    INL=a,
                    heating=b,
                    cooling=b + 4,
                    Cl=c,
                    change=b - a + 3.45,
                    curvature=min(
                        q["low"]
                        for q in guards
                        if q["name"] == nm and q["rule"] == label
                    ),
                )
            )
            if nm in ("bridge", "bridge4") and label in ("none", "full", "equal2_1"):
                for z in np.linspace(0, 0.10, 101):
                    if z:
                        x = np.r_[np.array(DATA[12].x) * (1 - z), z]
                        t, phase = upper(mu, "LNKC", "F", x)
                        ac = np.exp(mu("LNKC", "F", x, 900)[-1] / (R * 900))
                    else:
                        t, phase = upper(model, "LNK", "F", np.array(DATA[12].x))
                        ac = 0.0
                    curves.append(
                        dict(
                            name=nm,
                            rule=label,
                            x=z,
                            T=t,
                            first=phase,
                            pressure=float(pure["P1"]) * ac
                            + 2 * float(pure["P2"]) * ac**2,
                        )
                    )
    save("fourth", rows)
    save("path", curves)
    save("quad_guard", guards)


if __name__ == "__main__":
    run()
