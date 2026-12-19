"""Necessary conditions on tangent planes of g_mix/(RT) at one temperature."""

from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.special import xlogy, rel_entr
from itertools import combinations

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
sys.path.insert(0, str(HERE.parent / "cycle10"))
from response import DATA, ps, R, factor  # noqa: E402
from solids36 import costs  # noqa: E402
from events36 import HENRY  # noqa: E402

IDS = (15, 749, 750, 751, 752, 753, 754)
T0 = DATA[751].t - 10
E = np.eye(3)
NAMES = ("N", "NK", "KC")
CAP = (0.0, HENRY["NK"][2], HENRY["KC"][2])
S = "NKC"
A = "F"


def direction(k, u):
    if k == 0:
        return E[0]
    return (1 - u) * E[k] + u * E[k - 1]


def penalty(k, u, t):
    if k == 0:
        return 0.0
    return HENRY[NAMES[k]][1] * u / (R * t) + xlogy(u, u) + xlogy(1 - u, 1 - u)


def points(ids=IDS):
    return {i: (np.array(DATA[i].x), DATA[i].t) for i in ids}


def reference(m, x, t):
    return m(S, A, x, t) / (R * t)


def thermal(m, x, t, base):
    return reference(m, x, t) - reference(m, x, base) + costs(S, A, t)[0] / (R * t)


def options(parts):
    yield 0, 0.0, 0.0
    for k in (1, 2):
        for j in range(parts):
            yield k, CAP[k] * j / parts, CAP[k] * (j + 1) / parts


class Screen:
    def __init__(
        self,
        feeds,
        model="study38",
        base=T0,
        floor=0.2,
        band=0,
        parts=4,
        edges=20,
        margin=10,
        upper_only=False,
    ):
        self.feeds = feeds
        self.ids = list(feeds)
        self.m = ps.controls()[model]
        self.t = base
        self.parts = parts
        self.floor = floor
        self.rows = []
        self.n = 3 * len(feeds) + 1
        self.eye = np.eye(self.n)
        self.M = self.eye[-1]
        self.D = {i: self.eye[3 * j : 3 * j + 3] for j, i in enumerate(feeds)}
        self.low = {}
        self.high = {}
        self.add(-self.M, -floor, "floor")
        for i, (x, t) in feeds.items():
            a = self.D[i]
            self.high[i] = (
                t + margin,
                thermal(self.m, x, t + margin, base),
                band * abs(1 / (t + margin) - 1 / base) / R,
            )
            self.low[i] = (
                t - margin,
                thermal(self.m, x, t - margin, base),
                band * abs(1 / (t - margin) - 1 / base) / R,
            )
            if upper_only and i != 751:
                del self.low[i]
            for k, lo, h in options(parts):
                self.upper(i, k, lo)
                if h > lo:
                    self.upper(i, k, h)
            for z in E:
                self.add(z @ a, floor * np.log(x @ z), f"pure {i}")
            for j, (y, _) in feeds.items():
                if i == j:
                    continue
                b = self.D[j]
                kl = rel_entr(y, x).sum()
                self.add(y @ (a - b), -floor * kl, f"support {i} {j}")
                self.add(y @ (b - a) - self.M * kl, 0, f"ceiling {i} {j}")
                # Bound chemical potential changes by integrating the Hessian
                for w in E:
                    for sign in (-1, 1):
                        v = sign * w
                        F = (
                            factor(x, y, v)
                            if sign == 1
                            else factor(x, y, w) - w @ np.log(y / x)
                        )
                        self.add(
                            v @ (b - a) - F * self.M,
                            floor * (v @ np.log(y / x) - F),
                            f"path {i} {j} {v}",
                        )
        if edges:
            for p, q in combinations(range(3), 2):
                for u in np.arange(1, edges) / edges:
                    y = u * E[p] + (1 - u) * E[q]
                    z = np.array([u, 1 - u])
                    g = z @ self.m(S[p] + S[q], A, z, base) / (R * base)
                    for i, (x, t) in feeds.items():
                        kl = rel_entr(y, x).sum()
                        self.add(y @ self.D[i], g - floor * kl, f"edge lower {i}")
                        self.add(-y @ self.D[i] - self.M * kl, -g, f"edge upper {i}")

    def add(self, a, b, label):
        self.rows.append((a, b, label))

    def upper(self, i, k, u):
        t, v, b = self.high[i]
        w = direction(k, u)
        self.add(w @ self.D[i], penalty(k, u, t) - w @ v + b, f"liquid {i} {k} {u}")

    def lower(self, i, k, lo, h):
        t, v, b = self.low[i]
        # If an interior point precipitates, its tangent overestimator has
        # a positive endpoint. Subtract the tangent to the solid free energy.
        mid = (lo + h) / 2
        p = penalty(k, mid, t)
        slope = 0 if k == 0 else HENRY[NAMES[k]][1] / (R * t) + np.log(mid / (1 - mid))
        for u in sorted(set((lo, h))):
            w = direction(k, u)
            yield (
                -w @ self.D[i],
                w @ v + b - p - slope * (u - mid),
                f"solid {i} {k} {u}",
            )

    def solve(self, extra=()):
        rows = self.rows + list(extra)
        a, b, _ = zip(*rows)
        r = linprog(
            self.M,
            A_ub=np.asarray(a),
            b_ub=b,
            bounds=(None, None),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not r.success and r.status != 2:
            r = linprog(
                self.M,
                A_ub=np.asarray(a),
                b_ub=b,
                bounds=(None, None),
                method="highs-ipm",
                options={"presolve": False},
            )
        if r.status == 2:
            return None
        if not r.success:
            raise ArithmeticError(r.message)
        return r
