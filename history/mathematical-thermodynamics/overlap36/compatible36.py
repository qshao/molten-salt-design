"""Elastic penalty for competing preferences in a common projected mode."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
import os
import multiprocessing as mp

import numpy as np
from scipy.optimize import brentq
from ladder35 import R, save, CODE
from rubidium36 import polar, mixed, drives, markers, phases, SP_R, assessment
from sensitivity36 import SOFT_LAWS
from cage36 import tangent
from smooth36 import activate
from experiment36 import GROUP, scores, TAG, residuals, guard
from multi36 import host, T, U, pure_pressure
from solids36 import metrics

S = SOFT_LAWS[0]


@dataclass(frozen=True)
class Compatible:
    gate: str = "field"
    block: str = "lock"
    n: int = 0
    mult: float = 1.0
    kind: str = "work"
    shift: float | tuple = 0.0
    power: int = 12

    @property
    def key(self):
        return f"{self.gate}_{self.block}_n{self.n}_m{self.mult:g}_{self.kind}"

    def __call__(self, s, a, x, t):
        mu = (
            mixed(s, a, x, t, "S", self.shift, full=False)[0]
            if "R" in s or self.shift
            else S(s, a, x, t)
        )
        return mu + potential(self, s, a, x)[0]

    def state(self, s, a, x, t):
        if "R" in s or self.shift:
            raise ValueError(
                "use state5 for expanded cation sets or perturbed descriptors"
            )
        q = list(S.state(s, a, x, t))
        if len(s) == 1:
            return q
        dm, g, H = potential(self, s, a, x, True)
        q[0] = q[0] + dm
        q[1] += g
        q[2] += g
        q[7] = curvature(self, s, a, x, t, H)
        return tuple(q)


@lru_cache(16384)
def matrices(law, s, a):
    d, k, b, A, p, tm, h = polar(s, a, law.shift)
    B = 6 * p / (1 - 0.5 * (b[:, None] + b[None, :]))
    t = R * 0.5 * (tm[:, None] + tm[None, :])
    M = activate(A / (0.5 * (h[:, None] + h[None, :])), law.power)
    V = activate(p / t, law.power)
    L = activate(np.maximum(B - A, 0.0) / t, law.power)
    q = V * (1 - V)
    scale = {"work": A, "field": B, "mean": np.sqrt(A * B)}[law.kind]
    prior = {
        "field": q,
        "elastic": M * (1 - M),
        "both": M * q,
        "residual": L * (1 - L),
        "narrow": 4 * q * q,
    }[law.gate]
    # Matrix element i,j multiplies the blocker fraction x_i.
    short = d[:, None] < d[None, :]
    count = {
        "lock": np.where(short, 1 - L, L),
        "reverse": np.where(short, L, 1 - L),
        "short": short.astype(float),
        "long": (~short).astype(float),
        "mean": np.full_like(A, 0.5),
        "all": np.full_like(A, 0.5),
    }[law.block]
    penalty = law.mult * scale * prior * count
    return penalty


def polynomial(law, x):
    if law.block == "all":
        return x, np.ones_like(x), np.zeros_like(x)
    p = 1 / law.n if law.n else 0.0
    return (
        (1 - p) * x**3 + p * x**2,
        3 * (1 - p) * x**2 + 2 * p * x,
        6 * (1 - p) * x + 2 * p,
    )


def potential(law, s, a, x, full=False):
    x = np.asarray(x)
    M = matrices(law, s, a)
    c, g, h = polynomial(law, x)
    t = M @ x
    e = c @ t
    u = g * t + c @ M
    mu = u + (e - u @ x)
    if not full:
        return mu, e
    z = g[:, None] * M
    return mu, e, z + z.T + np.diag(h * t)


def curvature(law, s, a, x, t, H=None):
    """Independent derivative of S using the Schur complement of radial relaxation."""
    from rubidium36 import state_args
    from orientation36 import center

    d, k, eta, w, args, chi = state_args(s, a, "S", law.shift)
    rt = R * t
    if H is None:
        H = potential(law, s, a, x, True)[2]
    u = k * (d - x @ (k * d) / (x @ k))
    f = sum(center(t, *v, False) for v in args)
    D = tangent(x)
    return (
        1
        + np.linalg.eigvalsh(
            D.T @ (w + f + rt * chi - eta * np.outer(u, u) / (k @ x) + H) @ D
        )[0]
        / rt
    )


def phase(law, s, a, x):
    dm = potential(law, s, a, x)[0]

    def fun(t):
        mu = mixed(s, a, x, t, "S", law.shift, full=False)[0]
        v = drives(s, a, mu + dm, t)
        return max((val, k) for k, val in v.items())

    if fun(260.0)[0] < 0 or fun(1550.0)[0] > 0:
        return np.nan, "unbracketed"
    t = brentq(lambda u: fun(u)[0], 260.0, 1550.0, xtol=1.0e-8)
    return t, fun(t)[1]


def state5(law, s, a, x, t):
    """Return mixing potentials, excess G, H, Cp and relative curvature."""
    x = np.asarray(x)
    if (
        min(x) <= 0
        or abs(x.sum() - 1) > 1e-10
        or len(set(s)) != len(s)
        or len(x) != len(s)
        or t <= 0
    ):
        raise ValueError("use positive mole fractions on the active face and T in K")
    mu, g, h, c, minimum = mixed(s, a, x, t, "S", law.shift)
    dm, de, H = potential(law, s, a, x, True)
    if len(s) > 1 and law.mult:
        minimum = curvature(law, s, a, x, t, H)
    return mu + dm, g + de, h + de, c, minimum


def points(law, details=None):
    data = []
    for s, a, u, y, src in markers():
        x = np.array([u[0], 1 - u[0]])
        data.append((s, a, "curve", src, x, y[0]))
    for s, a, x, t, ref, role, width in phases():
        if role in ("primary", "other", "alternative"):
            data.append((s, a, role, ref, x, t))
    for (s, a), q in SP_R.items():
        if not q["Tcal"]:
            continue
        t = float(q["Tcal"])
        for u in np.arange(1, 20) * 0.05:
            x = np.array([u, 1 - u])
            data.append((s, a, "cal", q["eq"], x, assessment(s, a, x, t)[2]))
    err = {}
    for s, a, kind, label, x, y in data:
        if kind == "cal":
            t = float(SP_R[s, a]["Tcal"])
            z = mixed(s, a, x, t, "S", law.shift)[2] + potential(law, s, a, x)[1]
            who = ""
        else:
            z, who = phase(law, s, a, x)
            t = y
        if details is not None:
            details.append([law.key, s, a, kind, label, x[0], t, y, z, z - y, who])
        err.setdefault((kind, s, a), []).append(z - y)
    return err


def record(e):
    out = []
    for k in ("curve", "primary", "cal", "other", "alternative"):
        keys = [j for j in e if j[0] == k]
        score = [metrics(e[j]) for j in keys]
        loss = np.sqrt(np.mean([r * r for r, q in score]))
        m = np.argmax([q for r, q in score])
        out.append(
            [
                "rb_" + k,
                len(keys),
                sum(len(e[j]) for j in keys),
                loss,
                score[m][1],
                "".join(keys[m][1:]),
            ]
        )
    return out


REF = Compatible(mult=0)
ASSUME = Compatible()
LIB = [REF] + [
    Compatible(g, b, n, m, h)
    for g, b, n, m, h in product(
        ("field", "elastic", "both", "narrow"),
        ("lock", "reverse", "short", "long", "mean", "all"),
        (0, 1, 3, 6),
        (0.5, 1.0, 2.0, 3.0),
        ("work", "field"),
    )
    if n == 0 or b != "all"
]
LOOKUP = {q.key: q for q in LIB}
assert len(LOOKUP) == len(LIB)


def run(law):
    # Each polynomial leaves Cp unchanged, but composition curvature can be negative.
    err = points(law)
    e = residuals(law)
    rb = record(err)
    g = guard(law)
    low = min(row[4] for row in g)
    ch = []
    for s, a in SP_R:
        for t in (450.0, 600.0, 800.0, 1050.0, 1400.0):
            for x in np.arange(1, 12) / 12:
                ch.append(curvature(law, s, a, np.array([x, 1 - x]), t))
    rc = min(ch)
    ok = low > 0 and rc > 0
    rows = [[law.key, k, n, m, r, p, w] for k, n, m, r, p, w in rb]
    for k, v in err.items():
        rows.append(
            [law.key, k[0] + ":" + k[1] + k[2], 1, len(v), *metrics(v), "".join(k[1:])]
        )
    for v in scores(e, []):
        tag, count, rms, peak, worst = v[:5]
        rows.append(
            [law.key, tag, len(set(GROUP[TAG == tag])), count, rms, peak, worst]
        )
    r = pure_pressure("piecewise")
    act = np.exp(law(CODE, "F", host(U), T)[-1] / (R * T))
    pressure = act * r[0] + 2 * act**2 * r[1]
    summ = [
        law.key,
        low,
        rc,
        int(ok),
        pressure,
        *np.array([[v[4], v[5]] for v in rows if v[1] in TASK]).ravel(),
    ]
    return rows, summ


TASK = [
    "rb_curve",
    "rb_primary",
    "rb_cal",
    "rb_other",
    "anchor",
    "curve",
    "heatF",
    "heatCl",
    "cal",
    "triple",
    "quad",
]


def main():
    allrows = []
    summaries = []
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        for rows, summary in pool.imap(run, LIB, chunksize=3):
            allrows += rows
            summaries.append(summary)
    save("compatible_groups", "law group systems n rms peak worst", allrows)
    order = [v[1] for v in allrows if v[0] == REF.key and v[1] in TASK]
    assert len(order) == len(TASK)
    save(
        "compatible_scores",
        "law curvature rb_binary stable pressure "
        + " ".join(k + "_rms " + k + "_peak" for k in order),
        summaries,
    )
    details = []
    for law in (
        REF,
        ASSUME,
        Compatible(block="reverse"),
        Compatible(block="mean"),
        Compatible(block="all"),
    ):
        points(law, details)
    save(
        "compatible_points",
        "law system anion tag source x T target prediction error solid",
        details,
    )


if __name__ == "__main__":
    main()
