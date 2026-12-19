"""Fixed project inputs and liquid/solid conventions, without changes to the parent."""

from pathlib import Path
from functools import lru_cache
import sys
import numpy as np
import pandas as pd
from scipy.special import expit, xlogy
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT.parent / "validation"))
from audit import DATA, MODELS, R, d, p, drive, families, invariant, factors  # noqa: E402,F401
from validate_pairs import DB, vertices, scan  # noqa: E402,F401

N = "NKC"
L = "LKC"
groups = {
    "original": [15, *range(749, 755)],
    "other": list(range(755, 768)),
    "sodium": [15, *range(749, 768)],
    "lithium": [14, *range(722, 749)],
    "8a": [14, *range(722, 737)],
    "8b": [14, *range(737, 749)],
    "chloride": list(range(659, 674)),
}
anchor = {N: 15, L: 14}
E = np.eye(3)


def activity(s, x, t, model="study38"):
    return p(s, np.asarray(x), t, model)


@lru_cache(None)
def X(i):
    x = np.array(DATA[i].x)
    x.flags.writeable = False
    return x


@lru_cache(None)
def base(i, T, model="study38"):
    return activity(DATA[i].s, X(i), T, model)


def coexist(s, t):
    if s == N:
        return invariant(t)[0]
    assert s == L
    v = d(s, t)
    return np.array([-v[0], -v[1], 2 * (-22300 + 18.011 * t) / (R * t) + v[0]])


def states(s, t, P):
    return drive(s, P, t)


def allsolid(s, t):
    for k, e in zip(s, np.eye(len(s))):
        yield k, 0, e, 0
    for i, j, H, cap in families[s]:
        yield s[j] + s[i], cap, (np.eye(len(s))[i], np.eye(len(s))[j]), H
    if "L" in s and "C" in s:
        yield "LC", 0, np.array([0.5, 0, 0.5]), 0


def trial(s, t, key, u=0):
    return trial_cached(s, float(t), key, float(u))


@lru_cache(None)
def trial_cached(s, t, key, u):
    for k, cap, mat, H in allsolid(s, t):
        if k == key:
            if k == "LC":
                return mat, (22300 - 18.011 * t) / (R * t)
            if cap:
                assert 0 <= u <= cap + 1e-12
                w = (1 - u) * mat[0] + u * mat[1]
            else:
                w = mat
            return w, w @ d(s, t) - H * u / (R * t) - xlogy(w, w).sum()
    raise KeyError(key)


def solid_u(s, t, key, P):
    for i, j, H, cap in families[s]:
        if s[j] + s[i] == key:
            r = P + d(s, t)
            return min(cap, expit(r[j] - r[i] - H / (R * t)))
    return 0.0


def inherited_phase(i):
    s = DATA[i].s
    if s == N:
        return "KC" if i in [749, 750] else "N"
    if s == L:
        return "KC" if i <= 729 or i >= 746 else "LC" if i <= 734 or i >= 740 else "L"
    raise ValueError(s)


def root(s, x, q, model="study38", lo=None, hi=None):
    if lo is None:
        lo, hi = {N: (840, 1050), L: (650, 950), "NR": (600, 1250)}[s]

    def state(t):
        return states(s, t, activity(s, x, t, model) + q)

    def f(t):
        return max(state(t).values())

    if f(lo) < 0 or f(hi) > 0:
        lo, hi = 430.0, 1500.0
    T = brentq(f, lo, hi)
    z = state(T)
    return T, max(z, key=z.get)


def scores(errors):
    a = np.abs(errors)
    return dict(
        n=len(a),
        rms=np.sqrt(np.mean(a**2)),
        peak=np.max(a),
        strict=np.sum(a < 10),
        over40=np.sum(a > 40),
    )


def Bp(x, c, lam=0, a=None):
    if lam == 0:
        return c * np.log(x)
    r = x @ a
    return c * np.log(x) + lam * (r[..., None] * a - 0.5 * r[..., None] ** 2)
