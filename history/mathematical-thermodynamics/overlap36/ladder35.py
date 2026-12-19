"""Fixed-feature symbolic models for two neutral MX units in an open or closed cell."""

from pathlib import Path
from itertools import combinations, product
from functools import lru_cache
import csv
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
R = 8.314462618
EH = 2625499.64
BOHR = 0.529177210903
CATS = ("Li", "Na", "K", "Cs")
CODE = "LNKC"
ANIONS = ("F", "Cl")
RADIUS = np.array([0.76, 1.02, 1.38, 1.67])
PARAMS = {"F": (1.33, 7.9), "Cl": (1.81, 20.0)}


def read(name, folder="results"):
    with (HERE / folder / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def save(name, cols, rows):
    with (HERE / "results" / (name + ".csv")).open("w", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(cols.split())
        w.writerows(rows)


PURE = {q["salt"]: q for q in read("janaf", "inputs")}
PHASES = read("phases", "inputs")


def system(s):
    return np.array([CODE.index(k) for k in s])


def composition(q):
    return np.array([float(q["x" + k]) for k in CATS])[system(q["system"])]


def salts(s, a):
    return [CATS[i] + a for i in system(s)]


def pure(s, a):
    r = [PURE[k] for k in salts(s, a)]
    tm, hs, hl, cs, cl = np.array(
        [[float(q[k]) for k in ("Tm", "Hs", "Hl", "Cps", "Cpl")] for q in r]
    ).T
    return tm, 1000 * (hl - hs), cl - cs


def fusion(s, a, t, cp=False):
    t = np.asarray(t)[..., None]
    tm, h, c = pure(s, a)
    v = h * (1 - t / tm)
    if a == "Cl" and "C" in s:
        v[..., s.index("C")] += 3765 * np.maximum(0, 1 - t[..., 0] / 743.0)
    if cp:
        v += c * (t - tm - t * np.log(t / tm))
    return v


# Cost of splitting the same geometry versus field stabilization on an unlike contact.
@lru_cache(None)
def features(s, a):
    r, alpha = PARAMS[a]
    d = (RADIUS[system(s)] + r) / BOHR
    f = d**-2
    ind = 0.5 * EH * alpha * f**2
    diff = 0.5 * EH * alpha * (f[:, None] - f[None, :]) ** 2
    strain = EH * (1 / d[:, None] + 1 / d[None, :] - 4 / (d[:, None] + d[None, :]))
    np.fill_diagonal(strain, 0.0)
    return ind, diff, strain


TERMS = ("none", "ind", "strain", "relax", "compete", "screen", "coupled")
RULES = [("ideal", "none")] + [
    (mode, term)
    for mode, term in product(("direct", "cluster"), TERMS)
    if mode == "cluster" or term != "none"
]


def name(rule):
    return "_".join(rule) if rule[0] != "ideal" else "ideal"


def coupling(s, a, rule):
    ind, diff, strain = features(s, a)
    term = rule[1]
    if term == "smooth" or (isinstance(term, tuple) and term[0] == "smooth"):
        ratio = 1.0 if term == "smooth" else term[1]
        weight = (
            ratio
            * strain
            / np.where(ratio * strain + 2 * diff > 0, ratio * strain + 2 * diff, 1.0)
        )
        return weight * coupling(s, a, ("cluster", "screen")) - (1 - weight) * strain
    if isinstance(term, tuple):
        gate, left, right = term
        return np.where(
            switch(s, a, gate),
            coupling(s, a, (rule[0], left)),
            coupling(s, a, (rule[0], right)),
        )
    w = {
        "none": 0.0 * diff,
        "ind": -diff,
        "strain": strain,
        "relax": -strain,
        "compete": strain - diff,
        "screen": -(strain**2) / np.where(strain + diff > 0, strain + diff, 1.0),
        "coupled": -(strain + diff),
    }[term]
    return w


def kernel(s, a, t, rule, z=6):
    """Return raw log partition and conditional mean energy per two-unit cell."""
    t = np.asarray(t)[..., None, None]
    mode, term = rule
    ind, diff, strain = features(s, a)
    w = coupling(s, a, rule)
    if mode == "cluster":
        u = -(ind[:, None] + ind[None, :]) / z + w
        odds = -u / (R * t) - np.log(z - 1.0)
        logz = np.logaddexp(0.0, odds)
        p = np.exp(odds - logz)
        return logz, p * u, p
    k = -w / (R * t)
    return k, np.broadcast_to(w, k.shape), np.zeros_like(k)


def balance(x, k):
    """Unique symmetric pair allocation, sum over the second site = x."""
    y = 0.5 * (np.log(x) - np.log(k @ x))
    for _ in range(36):
        b = np.exp(y)
        p = b[..., None] * k * b[..., None, :]
        row = p.sum(-1)
        if np.max(abs(row - x)) < 2.0e-13:
            return b, p
        jac = np.eye(len(x)) * row[..., None] + p
        step = np.linalg.solve(jac, (row - x)[..., None])[..., 0]
        y -= np.clip(step, -1.0, 1.0)
    raise ArithmeticError("pair balance failed")


def state(s, a, x, t, rule, z=6):
    x = np.asarray(x, float)
    if np.any(x <= 0) or abs(x.sum() - 1) > 1.0e-10 or len(x) != len(s):
        raise ValueError("use active species only")
    logz, h, p = kernel(s, a, t, rule, z)
    u = logz.diagonal(axis1=-2, axis2=-1)
    k = np.exp(logz - 0.5 * (u[..., None, :] + u[..., None]))
    b, m = balance(x, k)
    mu = R * np.asarray(t)[..., None] * np.log(b)
    excess = mu @ x - R * np.asarray(t) * (np.log(x) @ x)
    enthalpy = 0.5 * ((m * h).sum((-1, -2)) - h.diagonal(axis1=-2, axis2=-1) @ x)
    return mu, excess, enthalpy, m, (m * p).sum((-1, -2))


def crossing(s, a, x, rule, z=6, cp=False):
    def drive(t):
        return fusion(s, a, t, cp) + state(s, a, x, t, rule, z)[0]

    t = brentq(lambda t: drive(t).max(), 300.0, 1650.0, xtol=1.0e-8)
    return t, s[drive(t).argmax()]


def anchors():
    data = []
    cells = []
    for a in ANIONS:
        for s in CODE:
            tm, h, c = pure(s, a)
            q = PURE[salts(s, a)[0]]
            data.append(
                [
                    a,
                    s,
                    q["salt"],
                    q["table"],
                    tm.item(),
                    h.item(),
                    h.item() / tm.item(),
                    c.item(),
                    q["Cp1300"],
                    q["Gf1300"],
                ]
            )
            for z in [4, 6, 8]:
                t = 1300.0
                p = state(s, a, [1.0], t, ("cluster", "none"), z)[-1]
                u = -2 * features(s, a)[0][0] / z
                cells.append(
                    [a, s, z, t, p, 0.5 * p * u, 0.5 * p * (1 - p) * u**2 / (R * t * t)]
                )
    save("pure", "anion system salt table Tm Hfus Sfus delta_Cp Cp1300 Gf1300_kJ", data)
    save("pure_clusters", "anion system z T closed H_raw Cp_raw", cells)


def exchange():
    # Reciprocal liquid exchange at 1300 K. Fixed equimolar cation and anion margins.
    rows = []
    for i, j in combinations(CATS, 2):

        def gf(k, a):
            return float(PURE[k + a]["Gf1300"]) * 1000

        dg = gf(i, "F") + gf(j, "Cl") - gf(i, "Cl") - gf(j, "F")
        for z in (1, 4, 6, 8):
            y = 1 / (1 + np.exp(dg / (2 * z * R * 1300)))
            rows.append([i, j, 1300, dg, z, y, 1 - y, 1 - y, y])
    save(
        "exchange",
        "cation_i cation_j T deltaG z F_given_i Cl_given_i F_given_j Cl_given_j",
        rows,
    )


def catalog():
    save("rules", "rule mode unlike", [[name(q), *q] for q in RULES])
    save(
        "features",
        "anion system U1 U2 P S",
        [
            [a, s, *features(s, a)[0], features(s, a)[1][0, 1], features(s, a)[2][0, 1]]
            for a in ANIONS
            for s in map("".join, combinations(CODE, 2))
        ],
    )


if __name__ == "__main__":
    anchors()
    exchange()
    catalog()


@lru_cache(None)
def switch(s, a, gate):
    i, p, b = features(s, a)
    t = pure(s, a)[0]
    thermal = R * (t[:, None] + t[None, :]) / 2
    return {
        "geometry": b > thermal,
        "field": b > 2 * p,
        "binding": (i[:, None] + i[None, :]) > 6 * thermal,
    }[gate]
