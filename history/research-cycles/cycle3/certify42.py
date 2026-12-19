"""Independent simplex subdivision for solid support. Binary64 with guard.

The archived common-crystal solver uses section optimization. This check uses
only triangle geometry, a cubic excess and supporting planes of t log t.
"""

from context42 import R, OUT, read, save, fmt
from chloride_phase42 import pure, MODELS
import network42  # noqa:F401
from itertools import product
from math import factorial, log
import numpy as np
from scipy.special import xlogy

MULTI = np.array([i for i in product(range(4), repeat=3) if sum(i) == 3])
X = MULTI / 3
B = np.prod(X[:, None, :] ** MULTI[None, :, :], axis=-1) * np.array(
    [6 / np.prod([factorial(j) for j in v]) for v in MULTI]
)
LIN = np.linalg.inv(B).T
J = np.eye(3)
A, D, E = (J + np.roll(J, 1, axis=0)) / 2
SPLIT = np.array([[J[0], D, A], [J[1], E, D], [J[2], A, E], [A, D, E]])
assert np.max(abs(np.einsum("ij,jk->ik", LIN.T, B) - np.eye(10))) < 1e-12
assert np.allclose(abs(np.linalg.det(SPLIT)), 0.25)


def field(Y, t, W, d):
    a, b, c = Y[..., 0], Y[..., 1], Y[..., 2]
    return (
        a * b * (7500 + 4600 * (a - b))
        + b * c * (15972 + t * (32.796 - 5.598 * log(t)) + 1639 * (b - c))
        + a * c * W
        - Y @ d
    )


def assess(t, W, d, tol=0.001):
    active = np.eye(3)[None, :, :]
    total = 0
    mn = 1.0e8
    best = np.inf
    peak = 0
    for depth in range(46):
        sz = len(active)
        total += sz
        peak = max(peak, sz)
        y = X @ active
        b = field(y, t, W, d)
        entropy = R * t * xlogy(y, y).sum(-1)
        v = entropy + b
        best = min(best, v.min())
        if v.min() < -tol:
            raise ValueError((d, t, W, best, depth))
        # Every row uses one ideal tangent. Start at the best vertex or
        # edge node (with a small floor). Try centroid as a second plane.
        polys = b @ LIN
        p = y[np.arange(sz), np.argmin(v, axis=1)]
        pivot = np.maximum(p, 1e-19)
        pivot /= pivot.sum(1)[:, None]
        mid = active.mean(1)

        # A linear function has Bernstein coefficients equal to its values
        # at the control positions in a degree-3 representation.
        def plane(c):
            a = R * t * np.einsum("nij,nj->ni", y, np.log(c))
            return np.min(polys + a, axis=1)

        bounds = np.maximum(plane(pivot), plane(mid)) - 1.0e-6
        ok = bounds >= -tol
        if ok.any():
            mn = min(mn, bounds[ok].min())
        if ok.all():
            return dict(
                tol=tol, minimum=mn, sample=best, depth=depth, total=total, peak=peak
            )
        active = (SPLIT[:, None, :, :] @ active[~ok]).reshape(-1, 3, 3)
        if len(active) > 1e6:
            raise ArithmeticError((depth, len(active), min(bounds)))
    raise ArithmeticError((t, W, d))


def vec(s):
    return np.array([float(x) for x in s.split("/")])


def main():
    import direction42  # noqa:F401

    rows = []
    for q in (
        read(OUT / "shared_reactions.csv")
        + read(OUT / "directed_reactions.csv")
        + read(OUT / "tri_reactions.csv")
    ):
        name = q["name"]
        W = int(q["W"])
        t = float(q["t"])
        if int(q["valid"]) == 0:
            continue
        x = vec(q["x"])
        x /= x.sum()
        d = MODELS[name]("LNK", "Cl", x, t) + pure("LNK", t)
        Y = np.array([vec(y) for y in q["Y"].split("|")])
        err = abs(field(Y, t, W, d) + R * t * xlogy(Y, Y).sum(-1)).max()
        assert err < 1e-5
        row = assess(t, W, d)
        rows.append(
            dict(model=name, W=W, case=q["case"], t=t, err=err, d=fmt(d), **row)
        )
    save(OUT / "solid_bounds.csv", rows)
    print(len(rows), max(q["total"] for q in rows), max(q["depth"] for q in rows))


if __name__ == "__main__":
    main()
