"""Interval arithmetic for extrema of the two central excess heat capacities.

Use the dimensionless field x as the independent variable to avoid implicit
root enclosures. Taylor triples store the constant, linear and quadratic terms.
"""

from mpmath import iv
from predict import COEFFICIENTS
from base import save
from scipy.optimize import brentq
from math import tanh

iv.dps = 28
V = iv.mpf


class Jet:
    def __init__(self, a, b=0, c=0):
        self.a, self.b, self.c = map(V, (a, b, c))

    def __add__(self, x):
        if not isinstance(x, Jet):
            x = Jet(x)
        return Jet(self.a + x.a, self.b + x.b, self.c + x.c)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.a, -self.b, -self.c)

    def __sub__(self, x):
        return self + -x

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        if not isinstance(x, Jet):
            x = Jet(x)
        return Jet(
            self.a * x.a, self.a * x.b + self.b * x.a, self.a * x.c + self.b * x.b + self.c * x.a
        )

    __rmul__ = __mul__

    def inv(self):
        q = 1 / self.a
        return Jet(q, -self.b * q * q, (self.b * self.b * q - self.c) * q * q)

    def __truediv__(self, x):
        return self * (x if isinstance(x, Jet) else Jet(x)).inv()

    def __rtruediv__(self, x):
        return self.inv() * x

    def exp(self):
        e = iv.exp(self.a)
        return Jet(e, self.b * e, (self.c + self.b * self.b / 2) * e)


def curve(name, a, b):
    _, h, J = COEFFICIENTS[name]
    x = Jet(V([a, b]), 1)
    e = x.exp()
    sh = (e - 1 / e) / 2
    ch = (e + 1 / e) / 2
    if name == "rotor":
        m = ch / sh - 1 / x
        f = 1 / (x * x) - 1 / (sh * sh)
    else:
        m = sh / ch
        f = 1 / (ch * ch)
    t = (h + J * m) / x
    D = 1 - J * f / t
    cp = x * x * f / D
    if name == "mean":
        constant = Jet("6.62607015e-34") * 299792458 * 1000000 / Jet("1.380649e-23")
        for l, s in [(19, 1), (31, 1), (17.75, -1), (36.75, -1)]:
            u = constant / (l * t)
            e = (u / 2).exp()
            w = u / (e - 1 / e)
            cp += s * w * w
    return t, D, cp


def proof(name):
    _, h, J = COEFFICIENTS[name]

    def field(t):
        def fn(x):
            y = 1 / tanh(x) - 1 / x if name == "rotor" else tanh(x)
            return t * x - h - J * y

        return brentq(fn, 0.01, 10.0)

    left, right = field(1360.0) - 0.00001, field(732.9) + 0.00001
    assert curve(name, left, left)[0].a > 1360 and curve(name, right, right)[0].a < V("732.9")
    # Isolate all stationary points. Prove strict concavity inside each
    # unresolved interval of adjacent patches via the second derivative.
    out = []

    def test(a, b, depth=0):
        t, D, cp = curve(name, a, b)
        if D.a > 0 and t.b < 0 and cp.a > 0:
            flag = 1 if cp.b > 0 else (-1 if cp.b < 0 else 0)
            if flag or (depth >= 15 and cp.c < 0):
                out.append([a, b, flag, float(D.a.a), float(cp.a.a), float(t.a.a), float(t.a.b)])
                return
        assert depth < 26
        m = (a + b) / 2
        test(a, m, depth + 1)
        test(m, b, depth + 1)

    test(left, right)
    flags = [r[2] for i, r in enumerate(out) if i == 0 or r[2] != out[i - 1][2]]
    assert flags == ([1] if name == "rotor" else [1, 0, -1]), flags
    mid = [r for r in out if r[2] == 0]
    return [
        name,
        left,
        right,
        len(out),
        min(r[3] for r in out),
        min(r[4] for r in out),
        int(len(mid) > 0),
        min((r[5] for r in mid), default=""),
        max((r[6] for r in mid), default=""),
    ]


if __name__ == "__main__":
    data = [proof(n) for n in ["rotor", "mean"]]
    print(data)
    save("shape_proof", "model xmin xmax cells gap cp_over_R stationary lower_K upper_K", data)
