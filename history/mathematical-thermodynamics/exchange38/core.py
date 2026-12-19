"""Thermodynamic primitives and frozen observations for Study 38."""

from pathlib import Path
from functools import lru_cache
from itertools import combinations
import csv
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
PRIOR = HERE.parent / "liquidus37"
sys.path.insert(0, str(PRIOR))
from study37 import LAWS, TAGS, locate, tie, upper, section, rms, fmt  # noqa: E402,F401
from rubidium36 import polar, drives  # noqa: E402,F401
from ladder35 import R  # noqa: E402,F401
from arrests36 import DATA  # noqa: E402,F401
from volume36 import base, tangent, shift  # noqa: E402,F401
from enclose36 import V12  # noqa: E402,F401
from neighbor36 import change, Neighbor  # noqa: E402,F401


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def save(p, rows):
    with (OUT / (p + ".csv")).open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0])
        out.writeheader()
        out.writerows(rows)


REF = read(PRIOR / "results/ledger.csv")
PARENTS = ("V12", "JV12")
IDS = [int(r["id"]) for r in REF if r["law"] == "V12"]
BIG = [i for i in IDS if len(DATA[i].s) >= 3]
SYS = sorted({(DATA[i].s, DATA[i].a) for i in BIG})
TRIPLES = sorted({("".join(c), a) for s, a in SYS for c in combinations(s, 3)})
assert len(IDS) == 391 and len(BIG) == 89


def key(i):
    return DATA[i].s + "-" + DATA[i].a


@lru_cache(None)
def features(s, a, r=0.0):
    d, k, beta, A, p, t, h = polar(s, a, r)
    B = 6 * p / (1 - 0.5 * (beta[:, None] + beta))
    pairs = np.triu_indices(3, 1)
    E = R * 0.5 * (t[:, None] + t)
    return {
        (v + label): float(m[i, j])
        for v, m in {
            "gap": (B - A) / E,
            "strain": 2 * A / (h[:, None] + h),
            "field": p / E,
            "ind": B / E,
            "net": B - A,
            "pol": 0.5 * (beta[:, None] + beta),
        }.items()
        for label, i, j in zip(["01", "02", "12"], *pairs)
    }


@lru_cache(None)
def triads(s, a):
    order = np.argsort(polar(s, a)[0])
    return [(tuple(ix), "".join(s[i] for i in ix)) for ix in combinations(order, 3)]


# All candidate terms are dimensionless f = 6 P(x) U(x).
# Give their raw composition gradient/Hessian before Gibbs projection.
def node(x, code):
    if code == "none":
        return 0.0, np.zeros(3), np.zeros((3, 3))
    atom = code[1:]
    w = weights(atom) if code[0] != "b" else None
    P = 6 * x.prod()
    v = 6 * x[[1, 2, 0]] * x[[2, 0, 1]]
    y, z, t = x
    A = 6 * np.array([[0.0, t, z], [t, 0.0, y], [z, y, 0.0]])
    if code[0] == "q":
        u = w @ x
        g = w
        H = np.zeros((3, 3))
    elif code[0] == "a":
        # Competing repeat states with weights exp(-w). Uninvolved neighbors are neutral.
        b = np.expm1(-w)
        Z = 1 + b @ x
        u = -np.log(Z)
        g = -b / Z
        H = np.outer(g, g)
    elif code[0] == "c":
        # Relative to a uniformly populated reference triad, allow only in-triple repeats.
        # An outside ion carries the mean Boltzmann weight.
        b = np.exp(-w)
        b = b / b.mean() - 1
        Z = 1 + b @ x
        u = -np.log(Z)
        g = -b / Z
        H = np.outer(g, g)
    elif code[0] == "m":
        # One shared binary state, each sign equally probable before the repeat is observed.
        z0 = w @ x
        u = -np.log(np.cosh(z0))
        g = -np.tanh(z0) * w
        H = -np.outer(w, w) / np.cosh(z0) ** 2
    elif code[0] == "b":
        u = np.log(6 / int(atom)) if atom.isdigit() else (1.0 if atom == "+" else -1.0)
        g = np.zeros(3)
        H = np.zeros((3, 3))
    else:
        raise ValueError(code)
    return P * u, v * u + P * g, A * u + np.outer(v, g) + np.outer(g, v) + P * H


@lru_cache(None)
def weights(atom):
    if atom in ("+", "-"):
        return np.ones(3) * (1 if atom == "+" else -1)
    a, b = map(int, atom)
    e = np.eye(3)
    return e[a] - e[b]


def correction(s, a, x, choices):
    n = len(x)
    f = 0.0
    h = np.zeros((n, n))
    g = np.zeros(n)
    for ix, label in triads(s, a):
        code = choices.get((label, a), "none")
        if code == "none":
            continue
        sl = list(ix)
        val, grad, H = node(x[sl], code)
        f += val
        g[sl] += grad
        h[np.ix_(sl, sl)] += H
    return g + f - x @ g, f, h


def law(parent, choices):
    def model(s, a, x, t):
        return LAWS[parent](s, a, x, t) + R * t * correction(s, a, x, choices)[0]

    return model


@lru_cache(None)
def sample(i, parent):
    q = DATA[i]
    return LAWS[parent], q.s, q.a, np.array(q.x)


def predict(i, parent, choices):
    model, s, a, x = sample(i, parent)
    inc = correction(s, a, x, choices)[0]

    def mu(s, a, x, t):
        return model(s, a, x, t) + R * t * inc

    return upper(mu, s, a, x)


def stats(indices, errors):
    systems = sorted(set(map(key, indices)))
    vals = np.array([errors[i] for i in indices])
    abs_e = abs(vals)
    by = [[errors[i] for i in indices if key(i) == s] for s in systems]
    return dict(
        n=len(indices),
        rms=float(rms(vals)),
        balanced=float(rms([rms(r) for r in by])),
        peak=float(abs_e.max()),
        worst=indices[np.argmax(abs_e)],
        passes=int(sum(abs_e < 10)),
        large=int(sum(abs_e > 40)),
        systems=len(systems),
        passed_systems=sum(max(map(abs, r)) < 10 for r in by),
    )


def base_H(s, a, x, t, parent):
    H = base(s, a, x, t) + shift(V12, s, a, x)[2]
    if parent == "JV12":
        H = H + change(Neighbor("C1", "joint", "spring", 1), s, a, x)[2]
    return H
