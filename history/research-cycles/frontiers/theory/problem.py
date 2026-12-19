"""Joint relative curvature and temperature-window diagnostics for two fluoride faces."""

from functools import lru_cache
from dataclasses import dataclass, field, replace
from itertools import permutations
import numpy as np
from scipy.special import xlogy
from base import (
    DATA,
    MODELS,
    R,
    X,
    base,
    coexist,
    trial,
    allsolid,
    solid_u,
    d,
    N,
    L,
    inherited_phase,
    anchor,
    groups,
    Bp,
    states,
    root,
    scores,
)
from cones import Cones, evaluate, Aff


@lru_cache(None)
def binG(pair, t, u, model):
    if u == 0 or u == 1:
        return 0.0
    x = np.array([u, 1 - u])
    return x @ MODELS[model](pair, "F", x, t) / (R * t)


@dataclass
class Case:
    ids: tuple
    mode: str = "total"  # total, correction
    model: str = "study38"
    t0: float = None
    floor: float = 0.0
    c: float = None
    lam: float = None
    vec: tuple = (1.0, -0.2, 0)
    anchor_T: float = None
    radius: float = 10.0
    band: float = 0.0
    bins: int = 12
    low: str = "assigned"  # assigned, none, selected
    low_choices: dict = field(default_factory=dict)
    bound: float = None
    spare: float = 0.0
    pair_spare: float = 0.0
    contact_spare: float = 0.0
    edge_spare: float = 0.0

    def __post_init__(self):
        self.ids = tuple(self.ids)
        self.s = DATA[self.ids[0]].s
        assert self.s in (N, L) and all(DATA[i].s == self.s for i in self.ids)
        if self.c is None:
            self.c = 0.5 if self.s == N else 0.38
        if self.lam is None:
            self.lam = 0.0 if self.s == N else 3.8
        if self.t0 is None:
            self.t0 = DATA[751 if self.s == N else 737].t - 10
        if self.anchor_T is None:
            self.anchor_T = DATA[anchor[self.s]].t
        if self.mode == "correction":
            assert self.model == "study38" and self.band == 0
        else:
            assert self.mode == "total"

    def change(self, **kw):
        return replace(self, **kw)


class Problem:
    def __init__(self, o):
        self.o = o
        self.s = o.s
        self.ids = o.ids
        self.e = anchor[self.s]
        self.sys = Cones()
        self.q = {i: self.sys.vec() for i in self.ids}
        self.ref = {i: base(i, o.t0, o.model) for i in self.ids}
        self.a = np.array(o.vec)
        self.M = self.sys.var() if o.bound is None else o.bound
        self.width = self.M - o.floor if o.mode == "total" else self.M
        self.sys.ge(self.width - 1e-5)
        if o.mode == "correction":
            self.sys.ge(self.width - o.c - o.lam * np.ptp(self.a) ** 2 / 4 - 1e-6)
            self.z = {i: self.q[i] + Bp(X(i), o.c, o.lam, self.a) for i in self.ids}
        else:
            self.z = {
                i: self.q[i] + self.ref[i] - o.floor * np.log(X(i)) for i in self.ids
            }
        self.pending = []
        self.fixed_low = {}
        self._input()
        self._cross()
        self._edge()

    def _input(self):
        o = self.o
        for i in self.ids:
            X(i)
            q = self.q[i]
            if i == self.e and o.anchor_T:
                t = o.anchor_T
                expect = coexist(self.s, t) - base(i, t, o.model)
                self.sys.label = ("anchor", i)
                for z in q - expect:
                    if o.band:
                        v = o.band * abs(1 / t - 1 / o.t0) / R
                        self.sys.ge(v + z)
                        self.sys.ge(v - z)
                    else:
                        self.sys.equal(z)
                continue
            lower = DATA[i].t - o.radius
            upper = DATA[i].t + o.radius
            self.high(i, upper, o.spare)
            if o.low == "none":
                continue
            if i in o.low_choices:
                choice = o.low_choices[i]
            elif o.low == "assigned":
                key = inherited_phase(i)
                u = (
                    0.15
                    if self.s == N and key == "KC"
                    else solid_u(self.s, lower, key, base(i, lower, o.model))
                )
                choice = (key, u)
            else:
                continue
            if choice is not None:
                self.low(i, lower, *choice, margin=o.spare)

    def high(self, i, t, margin=0):
        o = self.o
        mu = self.q[i] + base(i, t, o.model)
        margin -= o.band * abs(1 / t - 1 / o.t0) / R
        r = mu + d(self.s, t)
        for key, cap, mat, H in allsolid(self.s, t):
            self.sys.label = ("high", i, key)
            if cap:
                mult = self.sys.var()
                self.sys.ge(mult)
                host, solute = mat
                self.sys.logsum(
                    [
                        host @ r + margin + mult * cap,
                        solute @ r - H / (R * t) + margin - mult * (1 - cap),
                    ]
                )
            else:
                w, b = trial(self.s, t, key)
                self.sys.ge(-w @ mu - b - margin)

    def low(self, i, t, key, u=0, margin=0, relax=0):
        w, b = trial(self.s, t, key, u)
        self.sys.label = ("low", i, key)
        self.sys.ge(
            w @ (self.q[i] + base(i, t, self.o.model))
            + b
            - margin
            + relax
            + self.o.band * abs(1 / t - 1 / self.o.t0) / R
        )
        self.fixed_low[i] = (key, u)

    def _cross(self):
        for i, j in permutations(self.ids, 2):
            self.sys.label = ("contact", i, j)
            self.sys.logsum(
                self.z[j] - self.z[i], self.width, X(i), self.width - self.o.pair_spare
            )

    def _edge(self):
        o = self.o
        if o.bins == 0:
            return
        for i in self.ids:
            x = X(i)
            for omit in range(3):
                ix = [k for k in range(3) if k != omit]
                if o.mode == "correction" and not o.lam:
                    self.sys.label = ("edge", i, omit, 1)
                    self.sys.logsum(self.q[i][ix], o.c, x[ix], o.c - o.edge_spare)
                    self.sys.label = ("edge", i, omit, -1)
                    self.sys.logsum(
                        -self.q[i][ix],
                        self.width - o.c,
                        x[ix],
                        self.width - o.c - o.edge_spare,
                    )
                else:
                    for u in np.linspace(0, 1, o.bins + 1):
                        self.edge(i, omit, u)

    def edge(self, i, omit, u):
        ix = [k for k in range(3) if k != omit]
        y = np.zeros(3)
        y[ix] = [u, 1 - u]
        o = self.o
        ent = xlogy(y, y).sum()
        if o.mode == "total":
            pair = self.s.replace(self.s[omit], "")
            F = binG(pair, o.t0, float(u), o.model) - o.floor * ent
        else:
            F = o.c * ent + o.lam / 2 * (self.a @ y) ** 2
        a = F - y @ self.z[i]
        self.sys.label = ("edge", i, omit, 1)
        self.sys.ge(a - o.edge_spare)
        self.sys.label = ("edge", i, omit, -1)
        self.sys.ge(self.width * (ent - y @ np.log(X(i))) - a - o.edge_spare)

    def solve(self, objective=None, **kw):
        if objective is None:
            objective = self.M
        r = self.sys.solve(objective, **kw)
        self.r = r
        self.Q = {i: np.array([evaluate(z, r.x) for z in q]) for i, q in self.q.items()}
        self.cap = evaluate(self.M, r.x)
        self.zsol = {
            i: np.array([evaluate(z, r.x) for z in q]) for i, q in self.z.items()
        }
        return r

    def crossslack(self):
        width = evaluate(self.width, self.r.x)
        return {
            (i, j): -width * X(i) @ np.expm1((self.zsol[j] - self.zsol[i]) / width)
            for i, j in permutations(self.ids, 2)
        }

    def duals(self):
        return sorted(
            zip(self.sys.names, self.sys.multipliers), key=lambda z: -abs(z[1])
        )

    def residual(self):
        o = self.o
        v = {}
        for i in self.ids:
            q = self.Q[i]
            if i == self.e and o.anchor_T:
                t = o.anchor_T
                v[i, "anchor"] = (
                    max(abs(base(i, t, o.model) + q - coexist(self.s, t)))
                    - o.band * abs(1 / t - 1 / o.t0) / R
                )
                continue
            t = DATA[i].t + o.radius
            v[i, "high"] = (
                max(states(self.s, t, q + base(i, t, o.model)).values())
                - o.band * abs(1 / t - 1 / o.t0) / R
            )
            t = DATA[i].t - o.radius
            v[i, "low"] = (
                -max(states(self.s, t, q + base(i, t, o.model)).values())
                - o.band * abs(1 / t - 1 / o.t0) / R
            )
        return v

    def roots(self):
        assert self.o.band == 0
        return {i: root(self.s, X(i), q, self.o.model) for i, q in self.Q.items()}


if __name__ == "__main__":
    for group in ["original", "sodium", "8a", "8b", "lithium"]:
        for mode in ["total", "correction"]:
            o = Case(groups[group], mode=mode)
            pr = Problem(o)
            r = pr.solve()
            print(group, mode, r.status, r.obj, r.dual, "time", r.time, flush=True)
            if r.solved:
                print(
                    "min contacts",
                    min(pr.crossslack().values()),
                    "drive violation",
                    max(pr.residual().values()),
                )
                print(pr.duals()[:4])
