"""Necessary moment and exponential-tilt tests for equal-size ideal associates.

All field values are dimensionless partial mixing potentials. Solvers select
tangencies for a separate conservative test. No interaction energies are fit.
"""

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import sys
import warnings
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "theory"))
from base import (
    OUT,
    DATA,
    X,
    base,
    coexist,
    anchor,
    N,
    L,
    states,
    trial,
    MODELS,
    R,
    allsolid,
)
from total import scalar_edge
from problem import Case


@dataclass(frozen=True)
class Pair:
    i: int = 15
    j: int = 751
    model: str = "study38"
    anchor_t: float = None
    ref: float = None
    radius: float = 10

    @property
    def s(self):
        return DATA[self.i].s

    @property
    def T(self):
        return DATA[self.i].t if self.anchor_t is None else self.anchor_t

    @property
    def U(self):
        return DATA[self.j].t - self.radius

    @property
    def t(self):
        return self.U if self.ref is None else self.ref

    @property
    def x(self):
        return X(self.i)

    @property
    def y(self):
        return X(self.j)

    @property
    def p(self):
        return (
            coexist(self.s, self.T)
            + base(self.i, self.t, self.model)
            - base(self.i, self.T, self.model)
        )

    @property
    def offset(self):
        return base(self.j, self.U, self.model) - base(self.j, self.t, self.model)

    def evaluate(self, inc):
        return states(self.s, self.U, self.p + self.offset + inc)


@lru_cache(None)
def faces(o):
    F = []
    B = []
    for om in range(3):
        ix = [i for i in range(3) if i != om]
        s = o.s.replace(o.s[om], "")
        p = o.p[ix]

        def edge(u):
            f = np.array([u, 1 - u])
            return MODELS[o.model](s, "F", f, o.t) / (R * o.t) - p

        def h(u):
            return edge(u) @ [1, -1]

        u = brentq(h, 1e-14, 1 - 1e-14, xtol=1e-15)
        assert all(np.diff([h(v) for v in np.linspace(0.0001, 0.9999, 31)]) > 0)
        b = np.insert([u, 1 - u], om, 0)
        F.append(-b[ix] @ edge(u))
        B.append(b)
    return np.array(F), np.array(B)


def grouped(p, x, n, F=None, B=None):
    """Mass and fractional first moments for disjoint support categories."""
    V = np.exp(n * p)
    Z = np.diag(V)
    if F is None:
        return np.r_[V, 1 - V.sum()], np.vstack([Z, x - V])
    E = np.exp(n * F)
    mass = np.r_[V, E - V.sum() + V, 1 - sum(E) + sum(V)]
    mom = np.vstack([Z, B * E[:, None] + Z - V, x - E @ B + V])
    return mass, mom


def support_residual(n, P, Q):
    vals = []
    for j, prob in enumerate(P):
        vals.append((prob, j, -1, "mass"))
        ix = [j] if j < 3 else [k for k in range(3) if j != 3 + k]
        if len(P) == 4 and j == 3:
            ix = list(range(3))
        if len(ix) > n:
            vals.append((-prob, j, -1, "impossible"))
        for k in ix:
            if len(P) == 4 and j == 3:
                vals.append((Q[j, k], j, k, "nonnegative"))
                vals.append((((n - 1) / n) * prob - Q[j, k], j, k, "maximum"))
            else:
                vals.append((Q[j, k] - prob / n, j, k, "minimum"))
    return min(vals)


def best_tilt(n, P, Q, y, k):
    """Convex necessary constraints from the zeroth and first tilted moments."""
    U = n * Q / P[:, None]
    c = np.eye(3)[k]

    def val(z):
        v = U @ z
        r = np.maximum(v, -1)
        return np.array([P @ np.expm1(v) / n, P @ (r * np.exp(r)) / n - y @ z])

    def grad(z):
        v = U @ z
        r = np.maximum(v, -1)
        return np.vstack([np.exp(v) @ Q, ((1 + r) * np.exp(r)) @ Q - y])

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        r = minimize(
            lambda z: -c @ z,
            np.zeros(3),
            jac=lambda z: -c,
            method="SLSQP",
            constraints=[
                dict(type="ineq", fun=lambda z: -val(z), jac=lambda z: -grad(z))
            ],
            options={"ftol": 5e-14, "maxiter": 300},
        )
    mult = np.maximum(r.multipliers, 0)
    d = U @ r.x
    a = mult[0] * np.exp(d) + mult[1] * np.maximum(1 + d, 0) * np.exp(np.maximum(d, -1))
    b = mult[0] * (np.exp(d) * (1 - d) - 1) - mult[1] * np.maximum(d, -1) ** 2 * np.exp(
        np.maximum(d, -1)
    )
    rem = c + mult[1] * y - a @ Q
    # z_i <= -p_i, z_i >= sum(y p)/y_i-p_i by the pure contacts.
    return r.x, mult, a, b, rem, r.success


def trial_bounds(n, P, Q, y, p):
    inc = []
    details = []
    for k in range(3):
        z, mult, a, b, rem, success = best_tilt(n, P, Q, y, k)
        lo = y @ p / y - p
        bound = -(b @ P) / n + np.maximum(-p * rem, lo * rem).sum()
        if not np.isfinite(bound):
            bound = -p[k]
        inc.append(min(bound, -p[k]))
        details.append(dict(k=k, z=z, mult=mult, success=success))
    return np.array(inc), details


def explore(o, n, binary=True):
    p, x, y = o.p, o.x, o.y
    P, Q = grouped(p, x, n, *(faces(o) if binary else ()))
    v, j, k, typ = support_residual(n, P, Q)
    result = dict(
        i=o.i,
        j=o.j,
        model=o.model,
        assumed_T=o.T,
        t=o.t,
        low_T=o.U,
        n=n,
        binary=binary,
        min_slack=v,
        category=j,
        species=k,
        kind=typ,
        excluded=True,
    )
    if v < -1e-10:
        return result, []
    if min(P) <= 0:
        result["excluded"] = False
        return result, []
    inc, details = trial_bounds(n, P, Q, y, p)
    D = o.evaluate(inc)
    result.update(
        excluded=max(D.values()) < 0,
        maximum=max(D.values()),
        **{"upper_" + k: v for k, v in D.items()},
    )
    return result, details


def scan():
    rows = []
    for i, j in [(15, 751), (15, 750), (14, 737), (14, 723)]:
        for model in ("study38", "SP"):
            for T in DATA[i].t + np.array([-10, 0, 10]):
                for ref in (None, T):
                    o = Pair(i=i, j=j, model=model, anchor_t=float(T), ref=ref)
                    for binary in [True, False]:
                        for n in range(1, 19):
                            r, _ = explore(o, n, binary)
                            rows.append(r)
                            if not r["excluded"]:
                                break
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "equal_screen.csv", index=False)
    df["excluded_n"] = df.n - 1 + df.excluded.astype(int)
    df["reference"] = np.where(df.t == df.low_T, "upper feed", "invariant")
    tab = (
        df.groupby(["j", "model", "binary", "reference", "assumed_T"])
        .excluded_n.max()
        .unstack("reference")
        .reset_index()
    )
    tab.to_csv(OUT / "equal_summary.csv", index=False)
    print(tab.loc[tab.j == 751].to_string(index=False))
    print(tab.query("binary and assumed_T in [851.2,661.2]").to_string(index=False))


if __name__ == "__main__":
    scan()
