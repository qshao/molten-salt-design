"""Numerical examples for the joint event and thermal sensitivity calculations."""

import numpy as np
from scipy.optimize import brentq
from .properties import events, drops, field, Family
from .thermo import D, R, coeff, heat
from .metrics import scores
from .data import require, observations

gas = float(R)


def standard(s, t):
    a, b, c, e, f = map(float, coeff[s])
    return (a + t * (b + c * t + e * np.log(t)) + f / t) / (gas * t)


class Example:
    """Reintegrate a trial curvature independently of its search matrix."""

    def __init__(self, family, values):
        self.f = family
        values = np.asarray(values, dtype=float)
        require(
            values.shape == (family.size,) and np.isfinite(values).all(), "curve data"
        )
        self.v = values
        self.grid = np.array(family.grid, float)
        vals = values[:-2].reshape(family.n, -1)
        self.k = np.cumsum(vals * np.r_[1, np.diff(self.grid)], axis=1)
        require(np.max(abs(vals[:, 1:])) < family.limit, "slope")
        require(np.min(self.k[0]) > (-7 if family.n == 1 else -4), "curvature")
        if family.n == 2:
            require(np.min(self.k[1]) > 0, "nonconvex heat")
            for s, margin in enumerate([20926, 17683]):
                require(self.properties(1 - s)[0][s] + margin > 0, "transfer enthalpy")
        self.offset = (
            np.array([standard(i, t) for i, t in enumerate([1047.15, 880.15])])
            * family.shift
        )
        require(min(self.drive(0.582, 600)) > 0, "cold end")
        require(all(standard(s, 1100) < self.offset[s] for s in (0, 1)), "hot end")

    def properties(self, x):
        z = np.unique(np.r_[self.grid, x])
        half = np.diff(z) / 2
        q = z[:-1, None] + half[:, None] * (1 + np.array([-1, 1]) / np.sqrt(3))
        parts = []
        for k in self.k:
            w = half[:, None] * np.interp(q, self.grid, k)
            parts.append(
                np.array(
                    [-np.sum((w * q)[z[1:] <= x]), -np.sum((w * (1 - q))[z[:-1] >= x])]
                )
            )
        h = (
            np.array([heat(s, x) for s in (0, 1)])
            if self.f.n == 1
            else 1000 * gas * parts[1]
        )
        return h, -gas * parts[0]

    def drive(self, x, t):
        h, s = self.properties(x)
        return (
            np.array([standard(i, t) for i in (0, 1)])
            - self.offset
            + np.log([1 - x, x])
            + (h / t - s) / gas
        )

    def liquidus(self, x):
        return brentq(lambda t: max(self.drive(x, t)), 600, 1100)

    def activity(self, x, s, t):
        h, e = self.properties(x)
        return (x if s else 1 - x) * np.exp((h[s] / t - e[s]) / gas)

    def check(self, early_ids=None):
        errors = []
        for key, (x, t) in self.f.points.items():
            x = float(x)
            y = self.liquidus(x)
            errors.append(y - float(t))
            require(np.argmax(self.drive(x, y)) == self.f.primary[key], "primary phase")
        require(max(map(abs, errors)) < float(self.f.temperature_width), "liquidus")
        if self.f.mode not in ("free", "fixed"):
            require(max(abs(self.v[-2:])) <= float(self.f.width), "pure drop")
            for x, y, u, k, l in drops(self.f.mode, self.f.first_x):
                h = self.properties(float(x))[0] @ [float(1 - x), float(x)]
                require(
                    abs(h + float(k) * self.v[-2] + float(l) * self.v[-1] - float(y))
                    < float(u * self.f.width),
                    "heat constraint",
                )
        xe = brentq(lambda x: np.diff(self.drive(x, self.liquidus(x)))[0], 0.55, 0.61)
        te = self.liquidus(xe)
        if self.f.onset:
            require(float(self.f.onset[0]) < te < float(self.f.onset[1]), "invariant")
        readings = events()
        if early_ids is not None:
            readings = {key: readings[key] for key in early_ids}
        a, b = scores(errors), scores([te - float(t) for t in readings.values()])
        return dict(
            xe=xe,
            te=te,
            final_rms=a["rms"],
            final_max=a["worst"],
            early_rms=b["rms"],
            early_max=b["worst"],
            aK=self.activity(0.582, 0, 900),
            aLi=self.activity(0.4, 1, 900),
            aHot=self.activity(0.725, 0, 1070.51),
            H582=self.properties(0.582)[0] @ [0.418, 0.582],
            Kref=self.v[-2] if self.f.mode == "shared" else None,
            Liref=self.v[-1] if self.f.mode == "shared" else None,
        )


def candidate(f, objective):
    r = f.solve(objective, stable=True)
    require(r.success, r.message)
    return Example(f, r.x)


def anchor_check(shift):
    """Conditional on reported primary labels at the seven inputs."""
    train = {
        k: v
        for k, v in observations().items()
        if k in ("B3", "B4", "B7", "B10", "B11", "B12", "B13")
    }
    f = Family(shift=shift, train=train, mesh=200)
    result = []
    for key, (x, t) in observations().items():
        if key in train:
            continue
        roots = [[], []]
        for s in (0, 1):
            for j, y in enumerate(f.bounds(field(0, x, s))):

                def dr(temp):
                    return float(f.dr(x, s, D(temp)).const.mid) + float(y.mid)

                roots[j].append(brentq(dr, 600, 1100) if dr(600) > 0 else 600)
        low, high = map(max, roots)
        result.append(
            dict(
                shift=shift,
                key=key,
                low=low,
                high=high,
                radius=2 + (high - low) / 2,
                error=(low + high) / 2 - float(t),
            )
        )
    return result
