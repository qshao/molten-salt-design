"""Solve melting onsets, two-solid minima and four-phase reactions.

In a closed feed at first melting the dry solids span the feed. At a stationary
two-solid trough the liquid composition instead lies on their tie line.
"""

from functools import lru_cache
import numpy as np
from scipy.optimize import root, least_squares
from scipy.special import softmax
from context42 import R, fmt
from chloride_phase42 import MODELS, pure, onset42
from lattice42 import solid_mu, ge, wells, vector, grid
import network42  # noqa: F401


def encode(x):
    return np.log(np.asarray(x)[:-1] / x[-1])


def decode(v):
    return softmax(np.r_[v, 0.0])


def seed(W, tag):
    high = W > 50000
    a = 1.0e-8 if high else 0.015
    b = 1.0e-5 if high else 0.032
    if tag == "K":
        return np.array([a, 0.063, 0.937 - a])
    if tag == "N":
        return np.array([0.55 - b, 0.45, b])
    return np.array([0.853 - a, 0.147, a])


def stability(Y, t, W, d):
    margin = vector(grid(1500), d, t, W).max()
    v, z = wells(d, t, W, 300)[0]
    assert margin < v + 1e-4
    A = np.array([[1, 0], [0, 1], [-1, -1]])
    curv = min(
        np.linalg.eigvalsh(A.T @ (ge(y, t, W)[2] + np.diag(R * t / y)) @ A)[0]
        for y in Y
    )
    return v, curv


def equilibrium(name, W, labels, feed=None, guess=None):
    law = MODELS[name]
    k = len(labels)

    def parse(z):
        x = decode(z[:2])
        Y = np.array([decode(v) for v in z[2 : 2 + 2 * k].reshape(k, 2)])
        t = z[-1] * 100
        if k == 2:
            w = np.array([z[-2], 1 - z[-2]])
        else:
            w = None
        return x, Y, t, w

    def f(z):
        x, Y, t, w = parse(z)
        if min(x) < 1.0e-13 or Y.min() < 1e-40 or t < 350 or t > 1300:
            return np.full(len(z), 1e3)
        d = law("LNK", "Cl", x, t) + pure("LNK", t)
        v = np.r_[tuple((solid_mu(y, t, W) - d) / (R * t) for y in Y)]
        if k == 2:
            v = np.r_[v, (w @ Y - (x if feed is None else feed))[:2]]
        return v

    x0 = np.array([0.55, 0.078, 0.372])
    t0 = 620.0
    Y0 = np.array([seed(W, i) for i in labels])
    w0 = 0.59
    if feed is not None and k == 2:
        t0, x0 = onset42(name, "Lu", "LNK", tuple(feed))
        if labels == "LK":
            ns = max(
                0.005, min(0.17, (feed[1] - 0.055 * feed[2]) / (feed[0] + feed[1]))
            )
            Y0[0, 0] += Y0[0, 1] - ns
            Y0[0, 1] = ns
            yn = min(0.07, 0.55 * feed[1])
            Y0[1, 2] += Y0[1, 1] - yn
            Y0[1, 1] = yn
        w0 = 1.0 - feed[2] / Y0[1, 2]
    if guess is not None:
        x0, Y0, t0, w0 = guess
    z = np.r_[encode(x0), *[encode(y) for y in Y0], ([] if k == 3 else [w0]), t0 / 100]
    q = root(f, z, tol=1e-10)
    if np.max(abs(f(q.x))) > 1e-7:
        q = least_squares(f, z, ftol=1e-14, xtol=1e-14, gtol=1e-14, max_nfev=200)
    x, Y, t, w = parse(q.x)
    d = law("LNK", "Cl", x, t) + pure("LNK", t)
    err = np.max(abs(f(q.x)))
    if (
        err > 1e-7
        or min(np.linalg.norm(y - r) for j, y in enumerate(Y) for r in Y[:j]) < 1.0e-4
    ):
        return None
    if k == 3:
        w = np.linalg.solve(Y.T, x if feed is None else feed)
    gap, curv = stability(Y, t, W, d)
    mass = np.max(abs(w @ Y - (x if feed is None else feed)))
    assert mass < 1e-6
    return dict(t=t, x=x, Y=Y, w=w, err=err, gap=gap, curvature=curv, mass=mass)


def pack(sol):
    return dict(
        t=sol["t"],
        x=fmt(sol["x"]),
        Y="|".join(fmt(y) for y in sol["Y"]),
        w=fmt(sol["w"]),
        residual=sol["err"],
        excess=sol["gap"],
        min_curv=sol["curvature"],
        mass=sol["mass"],
        valid=int(sol["gap"] < 0.0001 and sol["curvature"] > 0),
        positive=int(sol["w"].min() > -1e-8),
    )


@lru_cache(None)
def triple(name, W):
    return equilibrium(name, W, "LNK")


def start(name, W, feed):
    p = triple(name, W)
    if p is not None and p["gap"] < 1.0e-4 and p["curvature"] > 0:
        w = np.linalg.solve(p["Y"].T, feed)
        if min(w) > -1e-7:
            return dict(p, w=w, mass=max(abs(w @ p["Y"] - feed)))
    for labels in ["LK", "NK"]:
        q = equilibrium(name, W, labels, feed)
        if (
            q is not None
            and q["gap"] < 1.0e-4
            and q["curvature"] > 0
            and q["w"].min() > -1e-7
        ):
            return q
    raise ValueError((name, W, feed))


def report():
    for name in ["38", "full1", "odd1"]:
        for W in [24700, 100000]:
            for ids in ["LK", "LNK", "NK"]:
                q = equilibrium(name, W, ids)
                if q is None:
                    print(name, W, ids, "unresolved")
                    continue
                print(
                    name,
                    W,
                    ids,
                    round(q["t"], 3),
                    np.round(q["x"], 4),
                    np.round(q["w"], 3),
                    round(q["gap"], 3),
                    round(q["curvature"], 3),
                )


if __name__ == "__main__":
    report()
