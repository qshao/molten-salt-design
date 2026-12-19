"""Local necessary constraints independent of any cubic interaction parameter."""

from itertools import product
import numpy as np
from scipy.optimize import brentq
from ladder35 import save
from experiment36 import SAMPLES
from solids36 import costs, liquid, phase, point
from multi36 import POOL

SALT = "LKC"
A = "Cl"
REF = next(q for q in SAMPLES if q.source == "CALPHAD2016")
X = np.array(REF.x)
T = REF.t


def direction(x):
    """Chemical-potential corrections from a unit cubic coefficient."""
    return np.prod(x) * (1 / x - 2)


def pure_drives(name, x, t, kind="table"):
    q, shift = costs(SALT, A, t, kind)
    q[-1] += shift
    return liquid(POOL[name], SALT, A, x, t) + q


def mixweight(x):
    # Eliminate the interaction term using just two pure competitors.
    z = direction(x)
    w = z[1] / (z[1] - z[0])
    assert 0 < w < 1 and abs(w * z[0] + (1 - w) * z[1]) < 1.0e-12
    return w


def lower(name, x, t, kind="table"):
    w = mixweight(x)
    v = pure_drives(name, x, t, kind)
    return w * v[0] + (1 - w) * v[1]


def witness(name, x, kind):
    """A positive value just below the root bounds the first melting point."""

    def d(t):
        return lower(name, x, t, kind)

    if d(T) <= 0:
        return np.nan, np.nan, np.nan
    r = brentq(d, T, 1200.0)
    t = np.floor((r - 1.0e-5) * 100) / 100
    if t <= T:
        return np.nan, np.nan, np.nan
    assert d(t) > 0
    return r, t, d(t)


def diagnostic(name, x, t, kind, mode):
    p = pure_drives(name, x, t, kind)
    z = direction(x)
    lo = -p[0] / z[0]
    hi = -p[1] / z[1]
    mu = liquid(POOL[name], SALT, A, x, t)
    d, *_ = phase(SALT, A, t, mu + lo * z, kind, mode)
    # The Li potential is decreasing in the coefficient. Verify monotonicities
    # for the non-Li solids. They give a useful additional upper restriction.
    zmin = min(z[1], z[2], z[0] * 2 / 3 + z[2] / 3, z[0] / 3 + z[2] * 2 / 3)
    assert zmin > 0
    return [*p, lo, hi, d]


def main():
    out = []
    table = []
    positions = []
    for name, kind in product(POOL, ("table", "janaf", "delta")):
        v = pure_drives(name, X, T, kind)
        z = direction(X)
        r, u, p = witness(name, X, kind)
        w = mixweight(X)
        for mode in ["mixed", "pure", "printed", "solutions"]:
            a, b, c, lo, hi, d = diagnostic(name, X, T, kind, mode)
            tab = point(SALT, A, X, POOL[name], kind, mode)
            out.append(
                [
                    name,
                    kind,
                    mode,
                    *X,
                    T,
                    tab[0],
                    tab[1],
                    *v,
                    *z,
                    w,
                    lo,
                    hi,
                    lower(name, X, T, kind),
                    r,
                    u,
                    u - T,
                    p,
                    d,
                ]
            )
        if name not in ["S", "W", "J", "Kohler", "Muggianu"]:
            continue
        for dx in [0.0005, 0.0025, 0.005, 0.01, 0.02, 0.03]:
            # Hexagonal perturbation of all three coordinates in 1/8 steps.
            trials = []
            for i, j in product(range(-8, 9), repeat=2):
                if abs(i + j) > 8:
                    continue
                x = X + dx * np.array([i, j, -i - j]) / 8
                r, u, p = witness(name, x, kind)
                d0 = lower(name, x, T, kind)
                trials.append([d0, u - T, *x])
            vals = np.array(trials)
            j = vals[:, 0].argmin()
            good = np.isfinite(vals[:, 1])
            k = np.nanargmin(vals[:, 1]) if good.any() else 0
            positions.append(
                [name, kind, dx, len(vals), good.sum(), *vals[j], *vals[k]]
            )
        for t in T + np.arange(0, 61):
            table.append(
                [
                    name,
                    kind,
                    t,
                    lower(name, X, t, kind),
                    *diagnostic(name, X, t, kind, "mixed"),
                ]
            )
    save(
        "cubic",
        "law kind mode xLi xK xCs observed predicted solid dLi dK dCs zLi zK zCs w minL maxK lower zero witness gap margin at_minL",
        out,
    )
    save("cubic_vs_t", "law kind T lower Li K Cs minL maxK at_minL", table)
    save(
        "cubic_positions",
        "law kind span n proved least gapHere xL xK xC margin smallest_nonzero_gap yL yK yC",
        positions,
    )


if __name__ == "__main__":
    main()
