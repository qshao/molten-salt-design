"""Dual bounds on salt properties and constrained examples at reported primary labels.

The mesh only proposes nonnegative multipliers. Rational constant cancellation
and integration of the full continuous kernels provide the outer bounds.
"""

import csv
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from importlib.resources import files
import numpy as np
from scipy.optimize import linprog
from .thermo import R, D, J, drive, fusion, iv, heat
from .data import observations, primaries, require
from .kernels import norm, scale


def events():
    with files("saltbounds").joinpath("basin.csv").open() as f:
        return {r["id"]: D(r["eutectic_C"]) + D("273.15") for r in csv.DictReader(f)}


def intersection(width):
    v = events().values()
    return max(v) - D(width), min(v) + D(width)


def drops(mode, first_x=None):
    """Common molar basis. The last coefficients multiply bounded pure-drop deviations."""
    first = D(".251") if mode == "prose" else F(250, 999)
    if first_x is not None:
        require(mode == "shared", "only shared transfers allow a revised assay")
        first = D(first_x)
    xs = [first, D(".595"), D(".749")]
    if mode in ("printed", "prose"):
        return [
            (x, D(y), D(u), 0, 0)
            for x, y, u in zip(
                xs, [-2830, -3530 if mode == "prose" else -3520, -3040], [130, 150, 50]
            )
        ]
    require(mode == "shared", "unknown calorimetry case")
    kc = D("75030") - D(".44") * D("51.287") - D(".08") * D("73.597")
    li = D("68160") - D(".44") * D("48.028") - D(".06") * D("63.245")
    rows = []
    for x, q, w, t0, t1 in zip(
        xs,
        [1059.07, 1216.56, 1324.74],
        [1.90, 2.71, 0.92],
        [297.62, 297.73, 297.48],
        [1070.41, 1070.51, 1070.39],
    ):
        mass = (1 - x) * D("74.551") + x * D("42.394")
        y = (
            D(q) * mass
            + (D(t0) - D("298.15")) * ((1 - x) * D("51.287") + x * D("48.028"))
            + (D("1070.51") - D(t1)) * ((1 - x) * D("73.597") + x * D("63.245"))
        )
        rows.append(
            (x, y - (1 - x) * kc - x * li, D(w) * mass, 1630 * (1 - x), 1770 * x)
        )
    return rows


@dataclass(frozen=True)
class Form:
    # intervals for constants, rational terms (field, x, s, weight), two box coefficients
    const: object
    terms: tuple = ()
    box: tuple = (0, 0)

    def times(self, q):
        return Form(
            self.const * J(q),
            tuple((i, x, s, z * q) for i, x, s, z in self.terms),
            tuple(b * q for b in self.box),
        )

    def __add__(self, b):
        return Form(
            self.const + b.const,
            self.terms + b.terms,
            tuple(m + n for m, n in zip(self.box, b.box)),
        )

    def moment(self, i):
        return sum((v * scale(x, s) for j, x, s, v in self.terms if i == j), F())


@lru_cache(None)
def integral(x, s, grid):
    # k(0), followed by constant k' values over each interval.
    a = np.array(grid[:-1], float)
    h = np.diff(np.array(grid, float))
    d = np.clip(float(x) - a, 0, h)
    if s:
        vals = -0.5 * (
            d * (1 - float(x)) ** 2
            + (h - d) * ((1 - a - d) ** 2 - (1 - a - d) * (h - d) + (h - d) ** 2 / 3)
        )
    else:
        vals = -0.5 * d * (float(x) ** 2 - a * a - a * d - d * d / 3)
    return np.r_[float(scale(x, s)), vals]


def field(i, x, s):
    return Form(J(0), ((i, D(x), s, F(1)),))


class Family:
    def __init__(
        self,
        mode="fixed",
        limit=None,
        mesh=100,
        shift=False,
        omit=(),
        onset=None,
        probe=".5821",
        train=None,
        scale_width=1,
        first_x=None,
        temperature_width=None,
    ):
        self.width = D(scale_width)
        require(0 < self.width <= 1, "width multiplier")
        require(
            mode == "shared" or (self.width == 1 and first_x is None),
            "shared transfers only",
        )
        # A common thermometer offset can reduce the available pointwise
        # tolerance without narrowing any calorimetric interval.
        self.temperature_width = (
            2 * self.width if temperature_width is None else D(temperature_width)
        )
        require(self.temperature_width > 0, "temperature half-width")
        self.first_x = first_x
        self.mode = mode
        self.n = 1 if mode == "fixed" else 2
        self.limit = limit or (24 if self.n == 1 else 12)
        self.shift = shift
        self.rows = []
        self.points = observations() if train is None else train
        labels = primaries()
        self.primary = {key: labels[key] for key in self.points}
        self.grid = tuple(
            sorted(
                {F(j, mesh) for j in range(mesh + 1)}
                | {x for x, t in self.points.values()}
                | {D(probe), D(".582"), F(250, 999), D(".595"), D(".749")}
            )
        )
        self.m = len(self.grid)
        self.size = self.n * self.m + 2
        for key, (x, t) in self.points.items():
            if key in omit:
                continue
            for s in (0, 1):
                self.rows.append(self.dr(x, s, t + self.temperature_width))
                if s == self.primary[key]:
                    self.rows.append(
                        self.dr(x, s, t - self.temperature_width).times(-1)
                    )
        if mode not in ("fixed", "free"):
            for x, y, u, k, l in drops(mode, first_x):
                z = self.molar(x) + Form(-J(y), (), (k, l))
                for sg in (-1, 1):
                    self.rows.append(
                        (z.times(sg) + Form(-J(u * self.width))).times(1 / (R * 1000))
                    )
        self.onset = onset
        if onset:
            # Sufficient for examples only, never used as necessary for exclusion.
            for s in (0, 1):
                self.rows.extend(
                    [
                        self.dr(D(probe), s, onset[0]).times(-1),
                        self.dr(D(probe), s, onset[1]),
                    ]
                )
        self.A = np.array([self.vector(row) for row in self.rows])
        self.b = np.array([-float(row.const.mid) for row in self.rows])

    def h(self, x, s):
        x = D(x)
        return Form(J(heat(s, x))) if self.n == 1 else field(1, x, s).times(1000 * R)

    def molar(self, x):
        x = D(x)
        return self.h(x, 0).times(1 - x) + self.h(x, 1).times(x)

    def activity(self, x, s, t):
        x, t = D(x), D(t)
        return (
            Form(iv.log(J(x if s else 1 - x)))
            + field(0, x, s)
            + self.h(x, s).times(1 / (R * t))
        )

    def dr(self, x, s, t):
        x, t = D(x), D(t)
        shift = J(0)
        if self.shift:
            ts = [D("1047.15"), D("880.15")][s]
            shift = fusion(s, J(ts)) / J(R * ts)
        if self.n == 1:
            return Form(drive(s, x, t) - shift) + field(0, x, s)
        return self.activity(x, s, t) + Form(fusion(s, J(t)) / J(R * t) - shift)

    def vector(self, row):
        v = np.zeros(self.size)
        for i, x, s, w in row.terms:
            v[i * self.m : (i + 1) * self.m] += float(w) * integral(x, s, self.grid)
        v[-2:] = list(map(float, row.box))
        return v

    def constraints(self, stable=False):
        """Return fresh solver arguments for a single liquid or a paired construction."""
        A, b = self.A, self.b
        limit = self.limit
        if stable:
            # Positive dissolution enthalpies at both dilution endpoints when h''>=0.
            extra = []
            for i, floor in enumerate([-6.99] if self.n == 1 else [-3.99, 0.001]):
                for j in range(self.m):
                    w = np.zeros(self.size)
                    w[i * self.m] = -1
                    w[i * self.m + 1 : i * self.m + 1 + j] = -np.diff(
                        np.array(self.grid, float)
                    )[:j]
                    extra.append((w, -floor))
            if self.n == 2:
                for s, hmin in enumerate([20926, 17683]):
                    extra.append(
                        (-self.vector(self.h(F(1 - s), s)) / 8300, (hmin - 1) / 8300)
                    )
            for s in (0, 1):
                val = self.dr(D(".582"), s, 600)
                extra.append((-self.vector(val), float(val.const.mid) - 1e-5))
            A = np.vstack([A, *[a for a, _ in extra]])
            b = np.r_[b - 1e-8, [v for _, v in extra]]
            limit -= 0.0001
        bounds = ([(None, None)] + [(-limit, limit)] * (self.m - 1)) * self.n + [
            (-float(self.width), float(self.width))
        ] * 2
        return dict(
            A_ub=A,
            b_ub=b,
            bounds=bounds,
            method="highs",
            options={
                "dual_feasibility_tolerance": 1e-10,
                "primal_feasibility_tolerance": 1e-10,
            },
        )

    def solve(self, target, stable=False):
        return linprog(-self.vector(target), **self.constraints(stable))

    def certify(self, target, dual):
        # Bound target - sum(lambda_j * lhs_j) from above, with free curvatures eliminated.
        require(
            not self.onset and len(dual) == len(self.rows),
            "outer bound requires necessary constraints",
        )
        lam = [max(F(), D(z)) for z in dual]

        def residual(i):
            return target.moment(i) - sum(
                l * r.moment(i) for r, l in zip(self.rows, lam)
            )

        j = max(range(len(lam)), key=lambda j: abs(self.rows[j].moment(0) * lam[j]))
        a = self.rows[j]
        if self.n == 1:
            lam[j] += residual(0) / a.moment(0)
        else:

            def det(r):
                return a.moment(0) * r.moment(1) - a.moment(1) * r.moment(0)

            k = max(range(len(lam)), key=lambda k: abs(lam[k] * det(self.rows[k])))
            b = self.rows[k]
            den = det(b)
            require(den != 0, "rank deficient dual")
            d0, d1 = residual(0), residual(1)
            lam[j] += (d0 * b.moment(1) - d1 * b.moment(0)) / den
            lam[k] += (a.moment(0) * d1 - a.moment(1) * d0) / den
        require(min(lam) >= 0, "negative multiplier")
        total = target
        for r, z in zip(self.rows, lam):
            if z:
                total = total + r.times(-z)
        cost = self.width * sum(map(abs, total.box))
        for i in range(self.n):
            terms = [(w, x, s) for j, x, s, w in total.terms if i == j and w]
            cost += self.limit * norm(terms)
        return total.const + J(cost)

    def bounds(self, target):
        ends = []
        for sign in (-1, 1):
            f = target.times(sign)
            lp = self.solve(f)
            require(lp.success, lp.message)
            upper = self.certify(f, -lp.ineqlin.marginals)
            require(
                upper.a > float(f.const.mid) - lp.fun - 1e-6, "bad dual orientation"
            )
            ends.append(upper * sign)
        return ends

    def constrain_invariant(self, lo, hi, upper):
        """Necessary conditions if T_E <= upper. Establish lo<x_E<hi first."""
        lo, hi, upper = map(D, (lo, hi, upper))
        require(lo < hi and self.onset is None, "bad bracket")
        # K saturation decreases with x, Li increases. At x_E neither
        # drive can be positive at upper, hence these two positive tests.
        margins = [self.bounds(self.dr(x, s, upper))[0] for s, x in enumerate([lo, hi])]
        require(all(m > 0 for m in margins), "uncertified invariant bracket")
        self.rows.extend([self.dr(hi, 0, upper), self.dr(lo, 1, upper)])
        self.A = np.array([self.vector(row) for row in self.rows])
        self.b = np.array([-float(row.const.mid) for row in self.rows])
        return [float(m.a) for m in margins]
