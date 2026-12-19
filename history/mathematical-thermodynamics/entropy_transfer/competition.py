"""Exchange with competing pure crystals, line compounds and binary solid solutions."""

from dataclasses import dataclass
from functools import cached_property
import numpy as np
from scipy.optimize import root
from scipy.special import expit, xlogy
from base28 import R
from phase_reference import fusion
from assembly import Mix
import solid


def conf(q):
    return xlogy(q, q) + xlogy(1 - q, 1 - q)


def redlich(y):
    return y * (1 - y) * (11300 + 50000 * y * y)


def order(y):
    return 11300 * (1 - 2 * y) + 50000 * y * y * (3 - 4 * y)


def branch(mu, t, kind):
    """Max over y of y mu - g_mix^s(y), report y, surplus and H_mix^s."""
    rt = R * np.asarray(t)
    mu = np.asarray(mu)
    if kind in ("LN", "NK", "KC"):
        c = {"LN": 18895.0, "NK": 24770.0, "KC": 10448.0}[kind]
        v = (mu - c) / rt
        return expit(v), rt * np.logaddexp(0.0, v), c * expit(v)
    if kind in ("KR", "RC"):
        omega = 2500.0 if kind == "KR" else 2000.0
        y = expit(mu / rt)
        # Fixed point contracts by at most 1250/(RT).
        for _ in range(21):
            y = expit((mu - omega * (1 - 2 * y)) / rt)
        h = omega * y * (1 - y)
    elif kind in ("Cs", "K"):
        # The equilibrium branch skips the interval [.45,.99] below 1400 K.
        # Solve the two strictly convex branches including their boundary values.
        if np.min(t) < 550 or np.max(t) > 1400:
            raise ValueError("Cs–K solid branch limits")
        a, b = (0.0, 0.45) if kind == "Cs" else (0.99, 1.0)
        # Log odds formulation avoids cancellation in dilute limits.
        lo = np.maximum((mu - 80000) / rt, -90.0)
        hi = np.minimum((mu + 80000) / rt, 90.0)
        lo = np.clip(lo, -90.0, 90.0)
        hi = np.clip(hi, -90.0, 90.0)
        lo = np.maximum(lo, -90.0 if a == 0 else np.log(a / (1 - a)))
        hi = np.minimum(hi, 90.0 if b == 1 else np.log(b / (1 - b)))
        lo = np.minimum(lo, hi)
        for _ in range(40):
            z = (lo + hi) * 0.5
            left = z * rt + order(expit(z)) < mu
            lo = np.where(left, z, lo)
            hi = np.where(left, hi, z)
        y = np.clip(expit(0.5 * (lo + hi)), a, b)
        h = redlich(y)
    else:
        raise ValueError(kind)
    return y, y * mu - rt * conf(y) - h, h


@dataclass(frozen=True)
class Crust:
    model: Mix
    ref: str = "SP"
    ss: str = "solution"
    middle: str = "carry"

    @cached_property
    def edge(self):
        if self.middle in ("PS", "PSsplit", "MP25", "zero"):
            e = self.model.edge(self.ref)
            return (
                None
                if e is None
                else solid.make(
                    e,
                    "PS" if self.middle == "PSsplit" else self.middle,
                    "keepH",
                    self.middle == "PSsplit",
                )
            )
        return self.model.edge(self.ref, self.middle)

    @cached_property
    def standard(self):
        return self.edge.standard() if self.edge else None

    @cached_property
    def phases(self):
        k = self.model.sys
        if self.ss not in ("none", "terminal", "solution", "henry", "weak", "joint"):
            raise ValueError(self.ss)
        # Each solution includes its solvent endmember in its closure.
        names = list(k)
        if self.ss != "none":
            if "LN" in self.model.edges:
                names[names.index("N")] = "NL"
            if "NK" in self.model.edges:
                names[names.index("K")] = "KN"
            if "KC" in self.model.edges and self.ss in (
                "solution",
                "henry",
                "weak",
                "joint",
            ):
                names[names.index("C")] = "CK" if self.ss == "henry" else "Cs"
                if self.ss != "henry":
                    # Preserve the separate KN branch if present.
                    if "K" in names:
                        names[names.index("K")] = "Ks"
                    else:
                        names.append("Ks")
            if "KR" in self.model.edges and self.ss in ("solution", "henry", "joint"):
                names[names.index("R")] = "RK"
                if "K" in names:
                    names.remove("K")
            if k == "RC" and self.ss in ("solution", "henry", "joint"):
                names = ["CR"]
        if self.ss == "joint" and "KN" in names:
            if "RK" in names or "Ks" in names:
                names.remove("KN")
        if self.edge:
            names.append("L" + k[-1])
        return names

    def prepare(self, x):
        """Precompute the edge basis. Return a function of temperature."""
        m = self.model
        x = np.asarray(x, float)
        if np.min(x) <= 0:
            raise ValueError("Specify an interior liquid")
        b = m.build(x)
        n = len(m.ids)
        unit = np.eye(n)
        ids = m.ids
        labels = self.phases
        std = self.standard

        def drives(t, full=False):
            t = np.asarray(t, float)
            temp = t[..., None]
            ex = b.partials(t)
            f = np.stack([fusion(i, t, self.ref) for i in ids], axis=-1)
            y = ex + f.reshape((3,) + (1,) * (ex.ndim - f.ndim) + f.shape[1:])
            y[0] += R * temp * np.log(x)
            if std:
                r = std(t)
                d = r[2] - 0.5 * (r[0] + r[1])
            P = []
            S = []
            for label in labels:
                if label in ("LR", "LC"):
                    w = 0.5 * (y[0, ..., 0] + y[0, ..., -1]) + d[0]
                    if full:
                        S.append(
                            (
                                0.5 * (unit[0] + unit[-1]) + 0.0 * w[..., None],
                                0.5 * (y[1, ..., 0] + y[1, ..., -1]) + d[1],
                            )
                        )
                elif len(label) == 1:
                    i = m.sys.index(label)
                    w = y[0, ..., i]
                    if full:
                        S.append((unit[i] + 0.0 * w[..., None], y[1, ..., i]))
                else:
                    sol, host, kind = {
                        "Cs": ("K", "C", "Cs"),
                        "Ks": ("K", "C", "K"),
                        "RK": ("K", "R", "KR"),
                        "CR": ("R", "C", "RC"),
                        "NL": ("L", "N", "LN"),
                        "KN": ("N", "K", "NK"),
                        "CK": ("K", "C", "KC"),
                    }[label]
                    i, j = m.sys.index(sol), m.sys.index(host)
                    potential = y[0, ..., i]
                    sub_h = y[1, ..., i]
                    sub_x = unit[i]
                    if (
                        self.ss == "joint"
                        and "NK" in m.edges
                        and label in ("Ks", "Cs", "RK")
                    ):
                        # Conditional Na occupancy on a K-family site. Cap z at 1/2
                        # so that removing K also removes this substitution channel.
                        r = m.sys.index("N")
                        gap = y[0, ..., r] - potential - 24770.0
                        z = np.minimum(0.5, expit(gap / (R * t)))
                        potential = potential + z * gap - R * t * conf(z)
                        if full:
                            sub_h = sub_h + z * (y[1, ..., r] - sub_h - 24770.0)
                            sub_x = unit[i] + z[..., None] * (unit[r] - unit[i])
                    q, u, h = branch(potential - y[0, ..., j], t, kind)
                    w = y[0, ..., j] + u
                    if full:
                        S.append(
                            (
                                unit[j] + q[..., None] * (sub_x - unit[j]),
                                y[1, ..., j] + q * (sub_h - y[1, ..., j]) - h,
                            )
                        )
                P.append(w)
            if full:
                return (
                    np.stack(P, axis=-1),
                    np.stack([s[0] for s in S], axis=-2),
                    np.stack([s[1] for s in S], axis=-1),
                )
            return np.stack(P, axis=-1)

        return drives


def highest(f, lo=600.0, hi=1360.0, steps=34, scan=False):
    """Liquidus with selected solids. A scan can bracket the *last* sign change."""
    if scan:
        grid = np.linspace(lo, hi, 77)
        a = np.asarray(f(hi)).shape[:-1]
        y = f(grid.reshape((-1,) + (1,) * len(a))).max(axis=-1)
        idx = np.where(
            y >= 0, np.arange(len(grid)).reshape((-1,) + (1,) * len(a)), -1
        ).max(axis=0)
        if idx.min() < 0 or idx.max() == len(grid) - 1:
            raise ValueError(("no bracket", idx.min(), idx.max()))
        lo = grid[idx]
        hi = grid[idx + 1]
    elif f(lo).max(axis=-1).min() < 0 or f(hi).max(axis=-1).max() > 0:
        raise ValueError("Outside bracket")
    for _ in range(steps):
        t = (lo + hi) / 2
        z = f(t).max(axis=-1) > 0
        lo = np.where(z, t, lo)
        hi = np.where(z, hi, t)
    t = (lo + hi) / 2
    d, s, h = f(t, True)
    a = np.argmax(d, axis=-1)
    return (
        t,
        a,
        np.take_along_axis(s, a[..., None, None], axis=-2)[..., 0, :],
        np.take_along_axis(h, a[..., None], axis=-1)[..., 0],
    )


def decode(z):
    v = np.exp(np.r_[z[:-1], 0.0])
    return v / v.sum(), z[-1] * 100


def inv(c, phases, x0, t0):
    """N-fold tie on a homogeneous liquid, report sign for excluded phases."""
    idx = [c.phases.index(p) for p in phases]
    n = len(c.model.ids)
    assert len(phases) == len(x0) == n

    def eq(z):
        x, t = decode(z)
        return c.prepare(x)(t)[idx] / 1000

    initial = np.log(np.asarray(x0[:-1]) / x0[-1])
    y = root(eq, np.r_[initial, t0 / 100], tol=2.0e-9)
    x, t = decode(y.x)
    if np.max(abs(y.fun)) > 1.0e-6 or np.min(x) < 1.0e-5:
        raise ValueError(("bad root", c, phases, x, t, y.fun))
    d, s, h = c.prepare(x)(t, True)
    spill = np.max(np.delete(d, idx), initial=-np.inf)
    A = s[idx]
    rank = np.linalg.matrix_rank(A, tol=1.0e-8)
    if rank == n:
        amounts = np.linalg.solve(A.T, x)
        if np.min(amounts) < -1.0e-7:
            name = "peritectic"
        else:
            name = "eutectic"
    else:
        amounts = np.full(n, np.nan)
        name = "singular"
    return dict(
        x=x,
        t=t,
        solids=A,
        latent=h[idx],
        amounts=amounts,
        kind=name,
        spill=spill,
        visible=spill < 1.0e-4,
        error=np.max(abs(d[idx])),
    )
