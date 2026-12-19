"""Common-anion binary and ternary excess properties at fixed pressure, in molar SI."""

from dataclasses import dataclass
from itertools import combinations
from math import cosh, exp, expm1, factorial, isfinite, log, prod, tanh

R = 8.314462618
T0 = 1000.0


@dataclass(frozen=True)
class Pair:
    # None means structurally absent. Unknown inputs must be left out of the system.
    u: float
    s: float | None = None
    c: float | None = None
    h: float | None = None
    j: float | None = None
    # (mixed, reference) characteristic temperatures in K, from external spectra.
    modes: tuple[tuple[float, float], ...] = ()

    def __post_init__(self):
        if self.u is None or not all(isfinite(v) for v in self.active()):
            raise ValueError("A finite energy and finite active parameters are required")
        if self.h is None and self.j is not None:
            raise ValueError("Coupling requires a field")
        if (self.h is not None and self.h <= 0) or (self.j is not None and self.j < 0):
            raise ValueError("Require h > 0 and J >= 0 on the active branch")
        for a, b in self.modes:
            if not all(isfinite(q) and q > 0 for q in (a, b)):
                raise ValueError("Expected positive finite characteristic temperatures")

    def active(self):
        return tuple(v for v in (self.u, self.s, self.c, self.h, self.j) if v is not None)

    def values(self, t):
        """G, H and Cp at the equimolar reference for this pair."""
        if not isfinite(t) or t <= 0:
            raise ValueError("Temperature must be positive in K")
        cp = self.c or 0.0
        enthalpy = self.u + cp * (t - T0)
        g = enthalpy - t * ((self.s or 0.0) + cp * log(t / T0))
        if self.h is not None:
            j = self.j or 0.0
            lo, hi = 0.0, 1.0
            for _ in range(64):
                m = (lo + hi) / 2
                y = (self.h + j * m) / t
                if tanh(y) > m:
                    lo = m
                else:
                    hi = m
            z = exp(-2 * y)
            var = 4 * z / (1 + z) ** 2
            d = 1 - j * var / t
            if d <= 0:
                raise ArithmeticError("Unresolved ordering susceptibility")
            log_z = log(cosh(y)) if y < 20 else y + log((1 + z) / 2)
            g += R * (j * m * m / 2 - t * log_z)
            enthalpy -= R * (self.h * m + j * m * m / 2)
            cp += R * y**2 * var / d
        for mixed, reference in self.modes:
            for theta, sign in ((mixed, 1), (reference, -1)):
                a = theta / t
                b = -expm1(-a)
                g += sign * R * t * log(b)
                enthalpy += sign * R * theta * exp(-a) / b
                cp += sign * R * (a / b) ** 2 * exp(-a)
        return g, enthalpy, cp


@dataclass(frozen=True)
class Liquid:
    labels: tuple[str, ...]
    descriptors: tuple[float, ...]
    pairs: tuple[Pair, ...]  # in combinations(labels, 2) order
    interval: tuple[float, float]
    exponent: float | None = None
    motif: tuple[tuple[int, int, int], float] | None = None

    def __post_init__(self):
        n = len(self.labels)
        if n not in (2, 3) or len(set(self.labels)) != n:
            raise ValueError("Supply two or three distinct components")
        if len(self.descriptors) != n or any(not isfinite(v) or v <= 0 for v in self.descriptors):
            raise ValueError("One positive external descriptor per component is required")
        if len(self.pairs) != n * (n - 1) // 2 or any(not isinstance(p, Pair) for p in self.pairs):
            raise ValueError("A missing pair cannot be assumed ideal")
        low, high = self.interval
        if not 0 < low < high or not isfinite(high):
            raise ValueError("Invalid temperature interval")
        if self.exponent is not None and not isfinite(self.exponent):
            raise ValueError("Invalid weight exponent")
        if self.motif is not None:
            powers, factor = self.motif
            if (
                n != 3
                or len(powers) != n
                or not isfinite(factor)
                or any(type(v) is not int or v < 1 for v in powers)
            ):
                raise ValueError("A ternary count must include every component")
        if self.count > 10:
            raise ValueError("More than ten active liquid parameters")

    @property
    def count(self):
        return (
            sum(len(p.active()) for p in self.pairs)
            + (self.exponent is not None)
            + (self.motif is not None)
        )

    def values(self, x, t):
        """Return excess G, H, Cp and the vector of partial molar excess Gibbs energies."""
        if (
            len(x) != len(self.labels)
            or any(not isfinite(v) or v < 0 for v in x)
            or abs(sum(x) - 1) > 1e-12
        ):
            raise ValueError("Expected nonnegative mole fractions summing to one")
        if not self.interval[0] <= t <= self.interval[1]:
            raise ValueError("Outside the declared temperature interval")
        w = [v ** (self.exponent or 0.0) for v in self.descriptors]
        d = sum(v * b for v, b in zip(x, w))
        g = enthalpy = cp = 0.0
        mu = [0.0] * len(x)
        for (i, j), p in zip(combinations(range(len(x)), 2), self.pairs):
            a, b, c = p.values(t)
            r = 2 * (w[i] + w[j]) / d
            q = r * x[i] * x[j]
            g += q * a
            enthalpy += q * b
            cp += q * c
            mu[i] += r * x[j] * a
            mu[j] += r * x[i] * a
            for k in range(len(x)):
                mu[k] -= q * a * w[k] / d
        if self.motif is not None:
            powers, factor = self.motif
            degree = sum(powers)
            coeff = R * t * factor * factorial(degree) / prod(factorial(a) for a in powers)
            term = coeff * prod(v**a for v, a in zip(x, powers))
            g += term
            # Polynomial derivatives remain finite when fractions vanish.
            for k, power in enumerate(powers):
                derivative = power * prod(
                    v ** (a - (i == k)) for i, (v, a) in enumerate(zip(x, powers))
                )
                mu[k] += coeff * derivative - (degree - 1) * term
        return g, enthalpy, cp, tuple(mu)
