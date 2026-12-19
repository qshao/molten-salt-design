"""Tradeoffs with the reported calorimetric intervals and liquidus data together."""

from moments import SOC, Field, OUT, np, pd
from local import R, drive, parent, Pool
from basinproof import P, r
from unknown import splits
from heats import X, H, U
from itertools import product

X = tuple(map(float, X))


def joint(split, tol, scale, budget, kind="heat", labels=None, more=()):
    o = SOC()
    points = [*X, *[v.x for v, s in split], *more]
    h = Field(o, points)
    g = Field(o, points)
    for x, y, u in zip(X, H, U):
        m = h.value(x, x) * R
        o.ge(m - (y - scale * u) / 1000)
        o.ge((y + scale * u) / 1000 - m)
    for v, side in split:
        for s in (0, 1):
            for sg in [-1, 1]:
                if sg == -1 and side != s:
                    continue
                t = v.t + sg * tol
                value = (
                    drive(r, s, v.x, t, "ideal")
                    + h.value(v.x, s) * (1000 / t)
                    + g.value(v.x, s)
                )
                o.ge(-sg * value)
    if kind == "heat":
        o.ge(budget / R - h.L)
        obj = g.L
    elif kind == "entropy":
        if budget is not None:
            o.ge(budget - g.L)
        obj = h.L
    else:
        obj = o.var()
        o.ge(obj - g.L)
        o.ge(obj - h.L)
    return o, h, g, obj


def one(args):
    tol, scale, kind, budget, n = args
    split = next(split for split in splits(P, tol) if sum(1 - s for v, s in split) == n)
    o, h, g, obj = joint(split, tol, scale, budget, kind)
    z = o.solve(obj, 1.0e-9)
    d = dict(tol=tol, scale=scale, kind=kind, budget=budget, split=n, status=z.status)
    if z.solved:
        d.update(
            value=z.obj,
            HL=h.L.val(z.x) * R,
            SL=g.L.val(z.x),
            hk=min(u.val(z.x) for u in h.k),
            sk=min(u.val(z.x) for u in g.k),
            node_min=min(
                4 + 1000 / 1100 * a.val(z.x) + b.val(z.x) for a, b in zip(h.k, g.k)
            ),
        )
    return d


def jobs():
    for tol, scale in product([2.0, 5.0, 10.0], [1.0, 1.25, 1.5]):
        for split in splits(P, tol):
            n = sum(1 - s for w, s in split)
            for kind, grid in [
                ("heat", [33.0, 40.0, 50.0, 80.0, 120.0, 200.0, 400.0]),
                ("entropy", [0.0, 2.0, 6.0, 10.0, 15.0, 24.0, None]),
                ("balanced", [None]),
            ]:
                for budget in grid:
                    yield tol, scale, kind, budget, n


def run():
    with Pool(4) as pool:
        A = pd.DataFrame(pool.map(one, jobs()))
    A.to_csv(OUT / "coupled.csv", index=False)
    print(A.query("tol==2 & scale==1 & split==8").round(4).to_string(index=False))
    print(A.query("kind=='balanced' & scale==1").round(3).to_string(index=False))


if __name__ == "__main__":
    run()
