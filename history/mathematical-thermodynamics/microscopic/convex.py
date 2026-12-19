"""Rational Bernstein certificates for the composition Hessian.

All intervals are inclusive. No rounding of nonrational weights inside the proof.
For given z and interaction values the nonideal rational Hessian numerator has
a finite polynomial representation. Enclose the weights by rational intervals
and evaluate their coefficient dependence with exact interval arithmetic.
"""

import math
from itertools import product
from fractions import Fraction as F
from base import R, TE, read, save, H0, HOT, D2
import numpy as np
from contact import calibrate
from ternary import Z


def rationals(lo, hi):
    return (F(str(lo)), F(str(hi)))


class Box:
    def __init__(self, a, b=None):
        self.lo = F(a)
        self.hi = F(b) if b is not None else self.lo
        assert self.lo <= self.hi

    def __add__(self, v):
        if not isinstance(v, Box):
            v = Box(v)
        return Box(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, v):
        return self + -v

    def __rsub__(self, v):
        return -self + v

    def __mul__(self, v):
        if not isinstance(v, Box):
            v = Box(v)
        u = [a * b for a, b in product([self.lo, self.hi], [v.lo, v.hi])]
        return Box(min(u), max(u))

    __rmul__ = __mul__


class Poly(dict):
    def __init__(self, c=0):
        super().__init__(
            c if isinstance(c, dict) else {(0, 0): c if isinstance(c, Box) else Box(c)}
        )

    def __add__(self, v):
        if not isinstance(v, Poly):
            v = Poly(v)
        out = Poly(self)
        for key, c in v.items():
            out[key] = out.get(key, 0) + c
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, v):
        return self + -v

    def __rsub__(self, v):
        return -self + v

    def __mul__(self, v):
        if not isinstance(v, Poly):
            v = Poly(v)
        out = Poly({})
        for (i, j), c in self.items():
            for (a, b), w in v.items():
                key = i + a, j + b
                out[key] = out.get(key, 0) + c * w
        return out

    __rmul__ = __mul__

    def grad(self, a):
        return Poly(
            {
                (i - 1 + a, j - a): c * (j if a else i)
                for (i, j), c in self.items()
                if (j if a else i)
            }
        )


X = Poly({(1, 0): Box(1)})
Y = Poly({(0, 1): Box(1)})
K = 1 - X - Y
P = X * Y * K


def power(x, n):
    o = Poly(1)
    for _ in range(n):
        o = o * x
    return o


def matrix(z, coeff, b, motif=False):
    # g/RT = numerator/d + polynomial. Denominator d>0 on composition triangle.
    d = X * z[0] + Y * z[1] + K * z[2]
    num = sum(
        v * 2 * (z[i] + z[j]) * c
        for i, j, v, c in zip([0, 0, 1], [1, 2, 2], [X * Y, X * K, Y * K], coeff)
    )
    pol = P * (Poly(b[0]) + (X - F(93, 200)) * b[1] + (Y - F(23, 200)) * b[2])
    if motif:
        pol = 20 * P * K * K * b[0]
    d3 = d * d * d

    def H(i, j):
        return (
            num.grad(i).grad(j) * d * d
            - (num.grad(i) * d.grad(j) + num.grad(j) * d.grad(i)) * d
            + 2 * num * d.grad(i) * d.grad(j)
            + pol.grad(i).grad(j) * d3
        )

    a, c, b = H(0, 0), H(1, 1), H(0, 1)
    determinant = (
        d3 * d3 + d3 * (X * (1 - X) * a + Y * (1 - Y) * c - 2 * X * Y * b) + P * (a * c - b * b)
    )
    return determinant


def net(p):
    # Duffy transform, lower ends of enclosing Bernstein coefficients.
    f = {}
    for (i, j), v in p.items():
        for k in range(j + 1):
            key = i + k, j
            f[key] = f.get(key, 0) + v * ((-1) ** k * math.comb(j, k))
    m, n = map(max, zip(*f))
    choose = math.comb
    conv = [(a, b, v * (F(1, choose(m, a) * choose(n, b)))) for (a, b), v in f.items()]
    den = math.lcm(*(c.lo.denominator for a, b, c in conv))
    coeff = [(a, b, int(c.lo * den)) for a, b, c in conv]
    return [
        [sum(v * choose(i, a) * choose(j, b) for a, b, v in coeff) for j in range(n + 1)]
        for i in range(m + 1)
    ], den


def split(line):
    l, r = [], []
    while line:
        l.append(line[0] << (len(line) - 1))
        r.append(line[-1] << (len(line) - 1))
        line = [a + b for a, b in zip(line, line[1:])]
    return l, r[::-1]


def prove(grid, den, depth=0):
    u = min(map(min, grid))
    if u > 0:
        return 1, depth, F(u, den)
    if depth >= 20:
        return 0, depth, F(u, den)
    child = [
        prove(list(zip(*h)), den << (len(grid[0]) - 1), depth + 1)
        for h in zip(*(split(row) for row in grid))
    ]
    return (
        sum(a for a, b, c in child) if all(a for a, b, c in child) else 0,
        max(b for a, b, c in child),
        min(c for a, b, c in child),
    )


def check(args):
    name, a, h, s, b0, b1, b2 = args
    if name in ("fit", "motif"):
        z = [
            Box(1),
            Box(*rationals("1.135452361875", "1.135452361895")),
            Box(*rationals("1.182776456895", "1.182776456915")),
        ]
    else:
        z = [
            Box(1),
            Box(*rationals("1.12546286773", "1.12546286776")),
            Box(*rationals("1.16904519444", "1.16904519446")),
        ]
    w = (Z / 3) ** (
        2 * np.arctanh(calibrate()) / np.log(4.1 / 3) if name in ("fit", "motif") else 0.5
    )
    assert all(v.lo <= F(float(t)) <= v.hi for v, t in zip(z, w))
    det = matrix(
        z,
        list(map(lambda x: F(str(x)), [a, h, s])),
        list(map(lambda x: F(str(x)), [b0, b1, b2])),
        motif=name == "motif",
    )
    count, depth, minimum = prove(*net(det))
    assert count > 0 and minimum > 0, (args, minimum)
    return [*args, count, depth, float(minimum)]


def run():
    from multiprocessing import Pool

    rows = read("stress")
    ok = [r for r in rows if r["roots"] == "1"] + [r for r in read("rotors") if r["count"] == "1"]
    assert all(
        -0.71 < float(r["gTE"]) / (R * TE) < -0.68
        and -0.71 < float(r["g1360"]) / (R * 1360) < -0.19
        and float(r.get("H1360", H0 + 184 * HOT + (int(r["j"]) - 10) * D2 / 10)) < 0
        and float(r["min_cp"]) > 0
        and -1.4 < float(r["B0"]) < -0.55
        and 4.1 < float(r["B1"]) < 4.3
        and 0.9 < float(r["B2"]) < 7.9
        for r in ok
    )
    assert all(-0.39 < float(r["lambda_"]) < -0.17 for r in read("motif_grid"))
    args = []
    for label in ["fit", "rms"]:
        for q in product([-0.28, -0.07], [-0.71, -0.19], [0.06, 0.07]):
            args.append([label, *q, 0, 0, 0])
            if label == "fit":
                for l in [-0.39, -0.17]:
                    args.append(["motif", *q, l, 0, 0])
                for b in product([-1.4, -0.55], [4.1, 4.3], [0.9, 7.9]):
                    args.append([label, *q, *b])
    with Pool(6) as pool:
        answer = pool.map(check, args)
    save("convex", "label gNa gK gNaK b0 b1 b2 patches depth min_det", answer)
    print(
        len(answer),
        sum(r[-3] == 0 for r in answer),
        min(r[-1] for r in answer),
        max(r[-2] for r in answer),
    )
    print((Z / 3) ** (2 * np.arctanh(calibrate()) / np.log(4.1 / 3)), (Z / 3) ** 0.5)


if __name__ == "__main__":
    run()
