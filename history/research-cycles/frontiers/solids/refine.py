"""Add supports after a cooler sample has fully melted. Source and phase sensitivity."""

from window import np, pd, OUT, D, MODELS, actual, point, c, partial
from support import solve, trial, shift, support
from functools import lru_cache
from dataclasses import replace
from itertools import product
from multiprocessing import Pool


def upper_case(k, j, cap, dt, omit=(), pieces=4, beyond=False):
    q = D[j]
    d = shift(q, dt)
    h = 2 * d / pieces
    g = [
        z
        for z in D.values()
        if z.a == q.a and z.s == q.s and z.source not in omit and int(z.i) not in omit
    ]
    extra = []
    if beyond:
        for i in g:
            for n in range(pieces):
                B = q.t - d + h * n
                for v in [
                    0,
                    0.25,
                    0.5,
                    1,
                    2.0,
                    5.0,
                    10.0,
                    15.0,
                    20.0,
                    30.0,
                    40.0,
                    50.0,
                    70.0,
                ]:
                    if i.t + shift(i, dt) + 0.000001 < B - v:
                        extra.append((i, B - v))
        extra = sorted(set(extra), key=lambda a: (a[0].i, a[1]))
    try:
        v = actual(k, j, cap, dt, omit, pieces, tuple(extra))
        bound = max(a["upper"] for a in v)
    except AssertionError:
        # An unbounded problem without a colder comparator is recorded separately.
        if min(i.t + shift(i, dt) for i in g) < q.t - d:
            raise
        v = []
        bound = np.inf
    for a in v:
        a.update(beyond=beyond, omit=str(omit))
    return dict(
        model=k,
        i=j,
        cap=cap,
        dt=dt,
        beyond=beyond,
        omit=str(omit),
        n=len(g),
        n_extra=len(extra),
        pieces=pieces,
        upper=bound,
    ), v


def tasks():
    for i, omit in [
        (750, [15, "10a", "10b", "10c", "10d"]),
        (751, [15, "10a", "10b", "10c", "10d"]),
        (57, ["SP", "square", "upper", ("SP", "square")]),
        (55, ["SP", "square", "upper", ("SP", "square")]),
        (109, ["old", "L4", "thesis", "S3"]),
        (100, ["old", "L4", "thesis", "S3"]),
    ]:
        for k in MODELS:
            for o in omit:
                yield k, i, 100, 10, (o,) if not isinstance(o, tuple) else o, 4, False
            for b in [False, True]:
                yield k, i, 100, 10, (), 16, b
            yield k, i, 150, 10, (), 8, True


def worker(task):
    return upper_case(*task)


def run():
    with Pool(3) as pool:
        res = pool.map(worker, tasks())
    z = pd.DataFrame([a for a, v in res])
    z.to_csv(OUT / "refine.csv", index=False)
    pd.DataFrame([v for _, rows in res for v in rows]).to_csv(
        OUT / "refine_proof.csv", index=False
    )
    print(
        z[(z.cap == 100) & (z.omit == "()")][
            ["i", "model", "pieces", "beyond", "n_extra", "upper"]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
