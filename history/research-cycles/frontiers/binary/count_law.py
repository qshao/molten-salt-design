"""Binary entropy completion conditional on one measured equilibrium contact."""

from dataclasses import dataclass
from functools import lru_cache
from math import comb
from edge_contact import contact, FEEDS, OUT, np, pd, c, R, brentq, CONTACT
from base_model import V12 as V12


@lru_cache(None)
def counts(n):
    return np.arange(n + 1), np.log(np.array([comb(n, i) for i in range(n + 1)], float))


def tilt(k, logw, m):
    def av(u):
        v = logw + k * u
        a = np.exp(v - v.max())
        return (k - m) @ a

    u = brentq(av, -120.0, 120.0, xtol=1.0e-14)
    v = logw + k * u
    vmax = v.max()
    a = np.exp(v - vmax)
    return u, vmax + np.log(a.sum()), a / a.sum()


def distribution(r, n):
    """At the contact determine mixed probabilities without adjusting any energy."""
    px = np.exp(n * np.array(r.p))
    remain = 1 - px.sum()
    target = n * (r.x - px[0]) / remain
    if remain <= 0 or not 1 < target < n - 1:
        return None
    if n == 3:
        mixed = np.array([2 - target, target - 1])
    else:
        k, l = counts(n)
        _, _, mixed = tilt(k[1:-1], l[1:-1], target)
    return np.r_[px[1], remain * mixed, px[0]]


@lru_cache(None)
def biases(r, n):
    z = distribution(r, n)
    if z is None:
        return None
    k, l = counts(n)
    assert abs(z.sum() - 1) < 1e-12 and abs(z @ k / n - r.x) < 1e-12
    v = np.log(z) - l - k * r.p[0] - (n - k) * r.p[1]
    assert max(abs(v[[0, -1]])) < 1e-12
    v[[0, -1]] = 0.0
    return v


@lru_cache(None)
def cubic(r):
    x = r.x
    z = x * (1 - x)
    h = r.gamma
    value = r.w @ h / z
    slope = (h[0] - h[1] - (1 - 2 * x) * value) / z
    return value - x * slope, slope


@dataclass(frozen=True)
class State:
    g: float
    grad: float
    hess: float
    enthalpy: float
    cp: float

    def mu(self, x):
        return self.g + np.array([1 - x, -x]) * self.grad

    def as_derivative(self):
        return c.Derivative(
            self.g,
            np.array([self.grad, 0]),
            np.diag([self.hess, 0]),
            self.enthalpy,
            self.cp,
        )


def from_raw(z):
    return State(
        z.g,
        z.v[0] - z.v[1],
        z.h[0, 0] + z.h[1, 1] - z.h[0, 1] - z.h[1, 0],
        z.enthalpy,
        z.cp,
    )


@lru_cache(120000)
def at_contact(r, n, x):
    z = x * (1 - x)
    if n == 0:
        a, b = cubic(r)
        u = a + b * x
        return z * u, (1 - 2 * x) * u + z * b, -2 * u + 2 * (1 - 2 * x) * b, 0.0, 0.0
    return molecular(r, n, x, 1.0)


def molecular(r, n, x, scale):
    k, l = counts(n)
    w = biases(r, n)
    u, a, P = tilt(k, l + scale * w, n * x)
    v = k - n * x
    var = P @ v**2
    h = x * np.log(x) + (1 - x) * np.log1p(-x)
    g = x * u - a / n - h
    d = u - np.log(x / (1 - x))
    H = n / var - 1 / (x * (1 - x))
    mean = P @ w
    heat = P @ (w - mean - (P @ (w * v)) / var * v) ** 2
    return g, d, H, -mean / n, heat / n


@lru_cache(30000)
def orig(r, x, t):
    return from_raw(c.Model().state(r.s, r.a, np.array([x, 1 - x]), t))


@lru_cache(30000)
def M0(r, x):
    return orig(r, x, r.T)


def edge(r, n, law, x, t):
    """Excess molar Gibbs, first two composition derivatives, enthalpy and Cp."""
    if law == "H" and n:
        g, d, h, H, cp = molecular(r, n, x, r.T / t)
        return State(
            R * t * g, R * t * d, R * t * h, R * r.T * H, R * (r.T / t) ** 2 * cp
        )
    g, d, h, _, _ = at_contact(r, n, x)
    if law == "H":
        return State(R * r.T * g, R * r.T * d, R * r.T * h, R * r.T * g, 0.0)
    if law == "S":
        return State(R * t * g, R * t * d, R * t * h, 0.0, 0.0)
    if law != "M":
        raise ValueError(law)
    f = orig(r, x, t)
    y = M0(r, x)
    return State(
        f.g + R * t * g - y.g * t / r.T,
        f.grad + R * t * d - y.grad * t / r.T,
        f.hess + R * t * h - y.hess * t / r.T,
        f.enthalpy,
        f.cp,
    )


def usable(r, n):
    return r.valid and (n == 0 or biases(r, n) is not None)


@dataclass(frozen=True)
class Binary(c.Canonical):
    n: int
    law: str

    @property
    def label(self):
        return ("cubic" if self.n == 0 else f"group{self.n}") + "_" + self.law

    def calc(self, s, a, x, t):
        assert len(s) == 2
        r = contact(CONTACT[s, a])
        return edge(r, self.n, self.law, x[0], t).as_derivative()


def library():
    return {
        m.label: m
        for n in [0, 3, 4, 6]
        for l in ["S", "H", "M"]
        for m in [Binary(n, l)]
    }


def invert():
    rows = []
    for i in FEEDS:
        r = contact(i)
        for n in [0, 3, 4, 6]:
            z = usable(r, n)
            L = []
            p = []
            if z:
                if n:
                    L = biases(r, n)
                    p = distribution(r, n)
                else:
                    L = cubic(r)
                for law in ("H", "S", "M"):
                    s = edge(r, n, law, r.x, r.T)
                    error = max(abs(s.mu(r.x) / (R * r.T) - r.gamma))
                    assert error < 1e-9, (i, n, law, error)
            rows.append(
                dict(
                    id=i,
                    system=r.key,
                    n=n,
                    valid=z,
                    terms=" ".join(map(str, L)),
                    probabilities=" ".join(map(str, p)),
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "moments.csv", index=False)


if __name__ == "__main__":
    invert()
