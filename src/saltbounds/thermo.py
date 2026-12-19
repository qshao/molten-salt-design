"""Interval Gibbs drives for pure terminal solids. Coefficients in J/mol, K."""

from fractions import Fraction as F
from functools import lru_cache
from mpmath.ctx_iv import MPIntervalContext

iv = MPIntervalContext()
iv.dps = 53
I = iv.mpf


def D(y):
    return F(str(y))


def J(x):
    x = F(x)
    return I(x.numerator) / x.denominator


# x is LiCl fraction. s=0 KCl terminal, s=1 LiCl.
R = D("8.314462618")
coeff = [
    list(map(D, "4755 215.399 .012734 -33.581 182000".split())),
    list(map(D, "4420 197.318 .016435 -31.966 0".split())),
]


def fusion(s, t):
    a, b, c, e, f = map(J, coeff[s])
    return a + t * (b + c * t + e * iv.log(t)) + f / t


def heat(s, x):
    # H=(a+b x)x(1-x) in J/mol.
    a = -17570
    b = -377
    return (1 - x) ** 2 * (a + 2 * b * x) if s else x * x * (a - b + 2 * b * x)


@lru_cache(None)
def drive(s, x, T):
    t = J(T)
    return iv.log(J(x if s else 1 - x)) + (fusion(s, t) + J(heat(s, x))) / (J(R) * t)
