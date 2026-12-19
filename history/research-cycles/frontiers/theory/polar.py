"""Evaluate the two extremal Gibbs interpolants at arbitrary positive interior feeds."""

from itertools import combinations
from functools import cached_property
import numpy as np
import pandas as pd
from scipy.special import logsumexp, expit
from scipy.optimize import minimize, brentq
from base import OUT, DATA, X, N, L, Bp, root, scores, anchor
from contacts import configuration, edge_max


class Polar:
    """Support of a convex downward closure with three continuous boundary arcs.

    For a prescribed vector list A of contacts, maximize x·log b over its polar.
    The log constraints contributed by boundary contacts are conjugates of the
    complementary boundary function. Return the chemical potential in units RT.
    """

    def __init__(self, o, Q, side, extra=None):
        self.o = o
        self.side = side
        assert side in (1, -1)  # +1 minimal correction, -1 maximal
        self.a = np.array(o.vec)
        self.C = C = o.bound
        self.xs = xs = np.array([X(i) for i in Q])
        qs = np.array(list(Q.values()))
        V = (Bp(xs, o.c, o.lam, self.a) + qs) / C
        if side == 1:
            self.logs = V
            self.edge_c = C - o.c
            self.edge_lam = -o.lam
        else:
            self.logs = np.log(xs) - V
            self.edge_c = o.c
            self.edge_lam = o.lam
        if extra is not None:
            y, W = extra
            self.logs = np.vstack([self.logs, W if side == 1 else np.log(y) - W])
        self.nodes = np.exp(self.logs)
        self.ix = list(combinations(range(3), 2))
        self.last = None

    def margins(self, z):
        if self.last is not None and np.array_equal(z, self.last):
            return self.have
        self.last = np.array(z)
        dots = self.nodes * np.exp(z)
        margins = 1 - dots.sum(axis=1)
        edge = np.empty(3)
        grads = np.zeros((3, 3))
        for k, (i, j) in enumerate(self.ix):
            loss, u = edge_max(z * self.C, (i, j), self.edge_c, self.edge_lam, self.a)
            edge[k] = -loss / self.C
            grads[k, i] = -u
            grads[k, j] = u - 1
        self.have = (np.r_[margins, edge], np.vstack([-dots, grads]))
        return self.have

    def value(self, x, start=None, tol=1e-14, check=False):
        if start is None:
            f = Bp(x, self.o.c, self.o.lam, self.a) / self.C
            start = np.log(x) - f if self.side == 1 else f
        r = minimize(
            lambda z: -x @ z,
            start,
            jac=lambda z: -x,
            constraints=[
                dict(
                    type="ineq",
                    fun=lambda z: self.margins(z)[0],
                    jac=lambda z: self.margins(z)[1],
                )
            ],
            method="SLSQP",
            options=dict(maxiter=100, ftol=tol),
        )
        z = r.x
        margins, J = self.margins(z)
        stationarity = max(abs(x + J.T @ r.multipliers))
        if min(margins) < -1e-8 or stationarity > 5e-6:
            if start is not None and tol > 1e-14:
                return self.value(x, None, 1e-14, check)
            raise ArithmeticError((r.message, min(margins), stationarity, x))
        loga = np.log(x) - z if self.side == 1 else z
        q = self.C * loga - Bp(x, self.o.c, self.o.lam, self.a)
        if check:
            return (
                q,
                z,
                dict(
                    residual=-min(margins),
                    stationarity=stationarity,
                    active=int(np.sum(margins < 1e-8)),
                    edge=int(np.sum(margins[-3:] < 1e-8)),
                ),
            )
        return q, z


def get(group, table="witness", **config):
    o = configuration(group, **config)
    df = pd.read_csv(OUT / (table + ".csv"), float_precision="round_trip")
    df = df[df.group == group]
    return o, {
        int(row.i): np.array([row.q0, row.q1, row.q2]) for row in df.itertuples()
    }


def withheld():
    checks = []
    errs = []
    stat = []
    for group in ("sodium", "original", "other", "lithium", "8a", "8b"):
        o, Q = get(group)
        ids = configuration("sodium" if o.s == N else "lithium").ids
        for side in (1, -1):
            poly = Polar(o, Q, side)
            held = []
            for i in ids:
                x = X(i)
                q, z, d = poly.value(x, check=True)
                if i in Q:
                    delta = max(abs(q - Q[i]))
                    checks.append(dict(group=group, side=side, i=i, delta=delta, **d))
                    assert delta < 2e-5
                else:
                    T, phase = root(o.s, x, q)
                    err = T - DATA[i].t
                    stat.append(
                        dict(
                            group=group,
                            side=side,
                            i=i,
                            observed=DATA[i].t,
                            T=T,
                            phase=phase,
                            error=err,
                            **d,
                        )
                    )
                    held.append(err)
            if held:
                errs.append(dict(group=group, side=side, **scores(held)))
    chk = pd.DataFrame(checks)
    print("max contact discrepancy", chk.delta.max())
    chk.to_csv(OUT / "contact_checks.csv", index=False)
    pd.DataFrame(stat).to_csv(OUT / "held.csv", index=False)
    df = pd.DataFrame(errs)
    print(df.to_string(index=False))
    df.to_csv(OUT / "held_scores.csv", index=False)


if __name__ == "__main__":
    withheld()
