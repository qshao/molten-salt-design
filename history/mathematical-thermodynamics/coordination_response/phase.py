"""Retrospective solid competition, using the same standards in all variants."""

import csv
from itertools import combinations

import numpy as np
from scipy.optimize import brentq, root
from probe import HERE, R, observations
from model import state
from flinak import pure_fusion

NOMINAL = np.array([0.465, 0.115, 0.42])
ASSAY = np.array([0.479, 0.116, 0.405])
MASS = np.array([25.938, 41.988, 58.0967])
PRIOR = HERE.parent / "microscopic"
BINARIES = tuple(combinations(range(3), 2))
EDGE = ("LiNa", "LiK", "NaK")


def read(name, key, value, cols):
    with (PRIOR / "results" / (name + ".csv")).open() as f:
        return np.array(
            [
                [float(row[c]) for c in cols.split()]
                for row in csv.DictReader(f)
                if row[key] == value
            ]
        ).T


def edge(x, pair):
    return (
        np.asarray(x)[..., None] * np.eye(3)[pair[0]]
        + (1 - np.asarray(x))[..., None] * np.eye(3)[pair[1]]
    )


def markers():
    x, _, y, _ = observations()["liquidus"]
    return (
        read("sodium_residuals", "name", "zero_reference", "xLi observed"),
        np.array([x, y]),
        read("holm_points", "name", "text", "xNa obs"),
    )


def drive(x, t, model):
    mu = state(x, t, model, extrapolate=True).mu
    with np.errstate(divide="ignore"):
        a, b, c = np.moveaxis(np.log(x) + (pure_fusion(t) + mu) / (R * t), -1, 0)
    return np.stack(
        [a, np.logaddexp(b, a - 18895 / (R * t)), np.logaddexp(c, b - 24770 / (R * t))], axis=-1
    )


def liquidus(x, model):
    return brentq(lambda t: max(drive(x, t, model)), 700.0, 1360.0, xtol=1e-9)


def binary_root(pair, model):
    i, j = pair

    def eq(v):
        z, t = v
        return drive(edge(z, pair), t, model)[[i, j]]

    guess = [(0.61, 922.15), (0.51, 765.0), (0.4, 992.15)][BINARIES.index(pair)]
    sol = root(eq, guess)
    x, t = sol.x
    if not sol.success or np.max(abs(eq(sol.x))) > 1e-8 or not 0 < x < 1:
        raise ArithmeticError(sol)
    return x, t


def ternary_root(model):
    def eq(z):
        a, b, t = z
        x = np.array([a, b, 1 - a - b])
        if min(x) <= 0:
            raise ValueError("Outside open triangle")
        return drive(x, t, model)

    sol = root(eq, [0.465, 0.115, 733.0])
    a, b, t = sol.x
    if not sol.success or np.max(abs(eq(sol.x))) > 1e-8:
        raise ArithmeticError(sol)
    return np.array([a, b, 1 - a - b]), t


def heat_fusion(x, t, model):
    u = np.exp(-18895 / (R * t))
    v = (1 - u) * np.exp(-24770 / (R * t))
    k = x[2] / (1 - v)
    n = (x[1] - k * v) / (1 - u)
    if min(k, n, 1 - k - n) <= 0:
        raise ValueError("Outside three-solid triangle")
    h = np.array([14518.0, 10847.0, 13763.0]) - t * t * np.array([0.008709, 0.004950, 0.007211])
    h += t * np.array([21.494, 23.978, 20.962]) - 2 * np.array([265000.0, 107000.0, 0]) / t
    return x @ h + state(x, t, model, extrapolate=True).h - k * v * 24770 - n * u * 18895
