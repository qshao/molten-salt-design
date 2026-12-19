"""Generate certificates for a pair of fields constrained by heats and liquidus."""

from coupled import joint, splits, P, r, drive, np, pd, R, X, H, U, OUT
from positive import rows_for_grid, linprog
from sharpen import knots
from scipy.optimize import brentq
from local import fusion
import json

S = list(splits(P, 2.0))


def weights(target, a, n):
    ident = [("H" + str(i), -1, sg) for i in range(3) for sg in (-1, 1)]
    ident += [
        (v.id, s, sg)
        for v, l in S[n - 7]
        for s in (0, 1)
        for sg in (-1, 1)
        if sg == 1 or s == l
    ]
    assert len(ident) == 48
    a = a[2:50]
    return dict(
        target=target,
        multipliers=[
            (*label, q) for label, q in zip(ident, a) if q > np.max(a) * 1.0e-9
        ],
    )


def extreme(x, s, sign, T, L=12.0):
    o, h, g, v = joint(S[1], 2.0, 1.0, None, "balanced", more=(x,))
    o.ge(L - v)
    if s == -1:
        obj = h.value(x, x) * R
    elif s == -2:
        obj = (h.value(x, 1) - h.value(x, 0)) * R
    else:
        obj = drive(r, s, x, T, "ideal") + h.value(x, s) * (1000 / T) + g.value(x, s)
    z = o.solve(-sign * obj, 2.0e-10)
    assert z.solved
    return -z.obj, weights((x, s, sign, T), o.multipliers, 8)


def construct():
    o, h, g, v = joint(S[1], 2.0, 1.0, None, "balanced")
    z = o.solve(v, 2.0e-11)
    grid = np.unique(
        np.round(np.r_[knots(h, z), knots(g, z), np.linspace(0.0, 1.0, 81)], 6)
    )
    n = len(grid)
    ident = np.eye(n * 2 + 1)
    A = []
    b = []

    def add(row, t=0.0):
        A.append(row)
        b.append(t)

    def row(x, s):
        y = rows_for_grid(grid, x)
        a = y[0, :-1] * (1 - s) + y[1, :-1] * s
        return a @ ident[:n], a @ ident[n : 2 * n]

    for i in [0, n]:
        k = ident[i].copy()
        lo = 0.001 if i == 0 else -3.999
        add(-k.copy(), -lo)
        for j, w in enumerate(np.diff(grid)):
            u = ident[i + j + 1]
            add(u - ident[-1])
            add(-u - ident[-1])
            k += w * u
            add(-k.copy(), -lo)
    for x, Hx, u in zip(X, H, U):
        h, g = row(x, x)
        for sg in [-1, 1]:
            add(sg * R * h, (sg * Hx + u) / 1000 - 1.0e-7)
    for a, l in S[1]:
        for s in (0, 1):
            h, g = row(a.x, s)
            for sg in [-1, 1]:
                if sg == -1 and s != l:
                    continue
                T = a.t + 2 * sg
                add(
                    sg * (h * (1000 / T) + g),
                    -sg * drive(r, s, a.x, T, "ideal") - 6.0e-8,
                )
    q = linprog(
        ident[-1],
        A_ub=A,
        b_ub=b,
        bounds=(None, None),
        method="highs",
        options={
            "primal_feasibility_tolerance": 1.0e-10,
            "dual_feasibility_tolerance": 1.0e-10,
        },
    )
    assert q.success
    print("upper", q.fun)
    y = q.x

    def val(x, s, T):
        a, b = row(x, s)
        return drive(r, s, x, T, "ideal") + a @ y * 1000 / T + b @ y

    def temp(x):
        return brentq(lambda t: max(val(x, s, t) for s in [0, 1]), 600.0, 1100.0)

    xe = brentq(lambda x: val(x, 0, temp(x)) - val(x, 1, temp(x)), 0.58, 0.586)
    te = temp(xe)
    print("eutectic", xe, te, row(xe, xe)[0] @ y * R)
    data = []
    for x in np.unique(np.r_[np.linspace(0.001, 0.999, 999), xe, [v.x for v in P]]):
        t = temp(x)
        yK, a = row(x, 0)
        yL, b = row(x, 1)
        K = yK @ y * R
        L = yL @ y * R
        h = (1 - x) * K + x * L
        Sx = -R * ((1 - x) * a + x * b) @ y
        data.append(
            dict(
                x=x,
                T=t,
                K=K,
                Li=L,
                S=Sx,
                H=h,
                HK=fusion("K", "Cl", t) / 1000 + K,
                HL=fusion("L", "Cl", t) / 1000 + L,
                heat=((1 - x) * fusion("K", "Cl", t) + x * fusion("L", "Cl", t)) / 1000
                + h,
                D0=val(x, 0, t),
                D1=val(x, 1, t),
            )
        )
    pd.DataFrame(data).to_csv(OUT / "joint_curve.csv", index=False)
    pt = [dict(id=v.id, x=v.x, t=v.t, T=temp(v.x), error=temp(v.x) - v.t) for v in P]
    pd.DataFrame(pt).to_csv(OUT / "joint_points.csv", index=False)
    return {
        name: dict(knots=grid.tolist(), slopes=y[i + 1 : i + n].tolist(), start=y[i])
        for name, i in [("h", 0), ("g", n)]
    }


cases = [
    ("cold", 0.58218, 625.30, [-1, -1]),
    ("hot", 0.5822, 628.92, [1, 1]),
    ("left", 0.5805, 627.44, [-1, 1]),
    ("right", 0.5839, 627.05, [1, -1]),
]


def run():
    d = {}
    for n, split in enumerate(S, 7):
        o, h, g, v = joint(split, 2.0, 1.0, None, "balanced")
        z = o.solve(v, 2.0e-10)
        print(n, z.obj)
        d[str(n)] = weights(None, o.multipliers, n)
    d["solution"] = construct()
    for label, x, T, sg in cases:
        for side, sign in enumerate(sg):
            a, e = extreme(x, side, sign, T)
            print(label, side, sign, a)
            d[label + str(side)] = e
    for sg in [-1, 1]:
        for name, s in [("H", -1), ("dH", -2)]:
            a, e = extreme(0.582, s, sg, 0)
            print(name, sg, sg * a)
            d[name + str(sg)] = e
    (OUT / "jointproof.json").write_text(json.dumps(d, indent=1))


if __name__ == "__main__":
    run()
