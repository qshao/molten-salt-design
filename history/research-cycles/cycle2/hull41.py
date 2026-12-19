"""Pointwise outer relaxation of composition-independent Gibbs ensembles.

The chemical potential map is affine on convex mixtures of scalar Gibbs
functions at fixed T and compositions, with composition-independent weights.
Take all binary exchanges independently, and the convex hull of all local
residuals plus all subsets of the original four residuals. No optimization
of model weights on the target data is required.
"""

from itertools import product
import numpy as np
from context41 import OUT, save, states, R, tables, IDS
from face_exchange import series
from surfaces import decompose, select
from environments import catalog
from ablation import pool


def options(s, a, x, t):
    pair, other, parts = decompose(s, a, x, t)
    ideal = R * t * np.log(x)
    base = select(x, (pair, other, {}), keep=()).mu(x) + ideal
    changes = np.array([(other[k] - v).mu(x) for k, v in pair.items()])
    residual = np.array([v.mu(x) for v in parts.values()])
    orbit = lambda p: np.array(list(product((0, 1), repeat=len(p)))) @ p
    f = orbit(changes)
    r = orbit(residual) + base
    if len(s) > 2:
        q = [m(s, a, x, t) for m in [*catalog().values(), *pool().values()]]
        r = np.vstack([r, q])
    else:
        assert abs(residual).max() < 1e-7
        r = base[None, :]
    return r, f


def endpoint(s, a, x, t, cold, W=2500):
    r, f = options(s, a, x, t)
    vertices = (r[:, None, :] + f[None, :, :]).reshape(-1, len(x))

    # For hot T take a single solid valid at every mixture of vertices.
    # At cold T maximize over every vertex and every solid available there.
    def test(mu):
        tab = states(s, a, mu, t, W)
        k = max(tab, key=lambda key: tab[key][0])
        v, y = tab[k]
        if not cold:
            v += np.min((vertices - mu) @ y)
        return v, k, y

    if cold:
        val, k, y = max((test(u) for u in vertices), key=lambda q: q[0])
        margin = -val
    else:
        center = vertices.mean(axis=0)
        val, k, y = max(
            (test(u) for u in [center, *r, *(r[0] + f)]), key=lambda q: q[0]
        )
        margin = val
    return dict(
        vertices=len(vertices),
        margin_Jmol=margin,
        phase=k,
        y="/".join(f"{z:.12g}" for z in y),
        excluded=int(margin > 1e-4),
    )


def calculate(record):
    i, s, a, x, t = record
    rows = []
    for side in [-1, 1]:
        for W in [2500, "collective"]:
            if W == "collective" and not (a == "F" and "K" in s and "R" in s):
                continue
            for dt in [10, 20, 30, 40, 50, 55, 60, 65, 70]:
                d = endpoint(s, a, x, t + side * dt, side == -1, W)
                rows.append(
                    dict(id=i, system=s + "-" + a, T=t, side=side, B_K=dt, solid=W, **d)
                )
                if not d["excluded"]:
                    break
    return rows


def aggregate(rows):
    from collections import defaultdict
    from math import sqrt

    out = []
    for panel, ids in [
        ("ledger", set(map(str, IDS))),
        ("table", {r[0] for r in tables()}),
    ]:
        for W in (2500, "collective", "either"):
            by = defaultdict(dict)
            systems = {}
            for r in rows:
                i = r["id"]
                if i not in ids:
                    continue
                systems[i] = r["system"]
                for k in [2500, "collective"]:
                    if r["solid"] == k or (
                        r["solid"] == 2500
                        and not (
                            "K" in systems[i]
                            and "R" in systems[i]
                            and systems[i].endswith("-F")
                        )
                    ):
                        by[i][k] = max(by[i].get(k, 0), r["B_K"] * r["excluded"])
            assert set(by) == ids
            x = {i: min(m.values()) if W == "either" else m[W] for i, m in by.items()}
            groups = defaultdict(list)
            for i, b in x.items():
                groups[systems[i]].append(b)
            mse = lambda g: sum(y * y for y in g) / len(g)
            out.append(
                dict(
                    panel=panel,
                    solid=W,
                    n=len(x),
                    min_fails=sum(y >= 10 for y in x.values()),
                    min_failed_systems=sum(max(g) >= 10 for g in groups.values()),
                    point_floor=sqrt(mse(list(x.values()))),
                    system_floor=sqrt(
                        sum(mse(g) for g in groups.values()) / len(groups)
                    ),
                    worst_floor=max(x.values()),
                    worst_ids=" ".join(
                        sorted(i for i, b in x.items() if b == max(x.values()))
                    ),
                    at_least_40=sum(y >= 40 for y in x.values()),
                )
            )
    save(OUT / "hull_bounds.csv", out)
    print(out)


if __name__ == "__main__":
    import multiprocessing as mp

    with mp.Pool(5) as p:
        rows = [r for q in p.map(calculate, list(series())) for r in q]
    save(OUT / "hull41.csv", rows)
    aggregate(rows)
