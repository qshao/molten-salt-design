"""Batched scalar-value implementation of the complete cycle 2 Gibbs hull."""

from itertools import combinations, product
import numpy as np
from scipy.special import xlogy
from context42 import R, V12, OUT, save, series
from surfaces import empirical, interaction
from environments import kernel, repeats, data, catalog
from ablation import pool
from hull41 import options

TRIALS = list(catalog().values()) + list(pool().values())


def vector(s, a, t, X):
    """Return Study 38 pair energy, independent exchange increments, residuals."""
    x = np.atleast_2d(X)
    n = len(s)
    assert (
        x.shape[1] == n and np.min(x) >= -1e-10 and np.max(np.abs(x.sum(1) - 1)) < 1e-9
    )
    x = np.maximum(x, 0.0)
    rt = R * t
    d, k, eta, w, *_ = interaction(s, a, t)
    _, _, _, C, trip = data(s, a)
    G = rt * xlogy(x, x).sum(1)
    rp = np.zeros(len(x))
    bp = np.zeros(len(x))
    e = []
    for i, j in combinations(range(n), 2):
        u = (1 + x[:, i] - x[:, j]) / 2
        p = x[:, i] * x[:, j]
        r = 0.5 * eta * k[i] * k[j] * (d[i] - d[j]) ** 2 / (k[j] + (k[i] - k[j]) * u)
        b = C[i, j] * u + C[j, i] * (1 - u)
        v = w[i, j] + r + b
        G += p * v
        h, z = empirical(s[i] + s[j], a)
        a0, a1, a2 = (v1 - t * v2 for v1, v2 in zip(h, z))
        e.append(p * (a0 + u * (a1 + u * a2) - v))
        rp += p * r
        bp += p * b
    if n == 2:
        return G, np.array(e).T, np.zeros((len(x), 1))
    radial = 0.5 * eta * ((x @ (k * d * d)) - (x @ (k * d)) ** 2 / (x @ k)) - rp
    eye = np.eye(n)
    residuals = []
    for m in TRIALS:
        K = kernel(s, a, t, m.z, m.thermal)
        fb, fo, fd, fr = getattr(
            m, "flags", (not m.raw, not m.raw, m.determinant, not m.raw)
        )
        v = 0.0
        for i, j in combinations(range(n), 2):
            if fb:
                q = (1 - K[j]) / (2 - K[j] - K[i])
                c = C[i, j] * q + C[j, i] * (1 - q)
            else:
                c = C[i, j] * eye[i] + C[j, i] * eye[j]
            v += x[:, i] * x[:, j] * (x @ c)
        v -= bp
        u = x @ K.T if fo else x
        occ = x * np.divide(
            -np.expm1(-V12.n * u), u, where=u > 0, out=np.full_like(x, float(V12.n))
        )
        repeat = 0.0
        Q = 0.0
        for ids, wgt, code in trip:
            vol = np.linalg.det(K[np.ix_(ids, ids)]) if fd else 1.0
            Q += wgt * vol * occ[:, ids].prod(1)
            c, dx, even = repeats(K if fr else eye, ids, code, m.rule)
            if dx is not None:
                c = x @ dx
                if even:
                    c = -np.log(np.cosh(c))
            repeat += 6 * rt * vol * x[:, ids].prod(1) * c
        shift = -rt * np.log1p(Q) / V12.share
        residuals.append(radial + v + repeat + shift)
        if m.raw:
            parts = np.array([radial, v, shift, repeat])
    subset = np.array(list(product([0, 1], repeat=4))) @ parts
    return G, np.array(e).T, np.vstack([subset, residuals]).T


def endpoints(G, D, V, pairs="all", residuals="all"):
    if pairs == "all":
        bot = G + np.minimum(D, 0.0).sum(1)
        top = G + np.maximum(D, 0.0).sum(1)
    elif pairs == "SP":
        bot = top = G + D.sum(1)
    elif pairs == "38":
        bot = top = G
    else:
        raise ValueError(pairs)
    if residuals == "same":
        return bot + V[:, min(15, V.shape[1] - 1)], top + V[:, min(15, V.shape[1] - 1)]
    return bot + V.min(1), top + V.max(1)


def test():
    rows = []
    for i, s, a, x, t in series():
        p, q = options(s, a, x, t)
        g, d, v = vector(s, a, t, x)
        ref = p @ x
        e = q @ x
        dd = np.array(list(product([0, 1], repeat=d.shape[1]))) @ d[0]
        ee = np.max(np.abs(e - dd))
        dr = np.max(np.abs(ref - g[0] - v[0]))
        assert ee < 1.0e-7 and dr < 1.0e-7, (i, ee, dr)
        lo, hi = endpoints(g, d, v)
        assert (
            abs(lo[0] - min(e) - min(ref)) < 1.0e-7
            and abs(hi[0] - max(e) - max(ref)) < 1.0e-7
        )
        rows.append(dict(id=i, exchange=ee, terms=dr, lo=lo[0], hi=hi[0]))
    save(OUT / "values.csv", rows)
    print(len(rows), max(r["exchange"] for r in rows), max(r["terms"] for r in rows))


if __name__ == "__main__":
    test()
