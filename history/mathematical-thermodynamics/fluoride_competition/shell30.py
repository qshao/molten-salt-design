"""A finite, globally balanced fluoride-centred shell variational model."""

from functools import lru_cache
from itertools import combinations_with_replacement as choose
from dataclasses import dataclass
import numpy as np
from scipy.special import gammaln
from base30 import R, D, SPRING, EH, BG

AF = np.array([7.8, 9.6, 10.7, 11.8])
AC = np.array([0.3, 1.1, 5.5, 16.3])
CN = np.array([4.0, 6.0, 8.0, 10.0])
PAIRS = list(choose(range(4), 2))
BONDS = [(i, j) for i, j in PAIRS if i != j]


@lru_cache(None)
def states(z, octa):
    if octa:
        assert z == 6
        # Three pairs of opposite vertices. Preserve degeneracies.
        axes = np.array(list(choose(range(len(PAIRS)), 3)))
        pairs = np.array(PAIRS)[axes]
        raw = pairs.reshape(-1, z)
        mult = np.array([np.bincount(a, minlength=10) for a in axes])
        logd = (
            gammaln(4)
            - gammaln(mult + 1).sum(1)
            + (pairs[:, :, 0] != pairs[:, :, 1]).sum(1) * np.log(2.0)
        )
        e2 = ((np.diff(D[pairs] ** -2, axis=2)) ** 2).sum((1, 2))
    else:
        raw = np.array(list(choose(range(4), z)))
        e2 = None
    n = np.array([np.bincount(row, minlength=4) for row in raw], float)
    if not octa:
        logd = gammaln(z + 1) - gammaln(n + 1).sum(1)
    return n, logd, e2


def mismatch(f, k, q):
    mean = ((f * k) @ q) / (f @ k)
    return 0.5 * np.sum(f * k * (q - mean[:, None]) ** 2, axis=1)


def transfer(n):
    """Neutral split response. Pure-state gauge is removed in energies()."""
    s = AC / D**2
    sf = 1 / (n @ (D**2 / AF) / n.sum(1))
    v = 1 / D
    u = (n @ (s * v)) / (sf + n @ s)
    dq = s * (v - u[:, None])
    return -0.5 * EH * ((n * dq) @ v), dq


def vib(n, t):
    # Three F modes, isotropic trace of radial force tensor, fixed cations.
    theta = (EH / R) * np.sqrt((n @ SPRING) / (3 * EH * 18.998403 * 1822.88849))
    u = theta / (2 * t)
    a = u / np.tanh(u)
    return (
        3
        * R
        * np.stack([t * np.log(np.sinh(u) / u), t * (a - 1), (u / np.sinh(u)) ** 2 - 1])
    )


@lru_cache(None)
def binary_scale():
    # Equimolar enthalpy, fixed at 900 K, reference control only.
    x = np.array([(0.5 * (np.eye(4)[i] + np.eye(4)[j])) for i, j in BONDS])
    return 4 * BG["off"].model.build(x).bulk(900.0)[1]


@lru_cache(None)
def static(z, key, octa):
    n, ld, e2 = states(z, octa)
    f = n / z
    alpha = 1 / (f @ (1 / AF))
    a = np.zeros(len(f))
    for term in key.split("+"):
        if term == "cloud":
            a += mismatch(f, EH / AF, AF ** (1 / 3))
        elif term == "shared":
            a += mismatch(f, EH / AF, AF / D**2)
        elif term == "wall":
            a += mismatch(f, SPRING, D)
        elif term == "fixed":
            a += mismatch(f, np.full(4, EH / AF.mean()), AF / D**2)
        elif term == "pair":
            a += sum(
                n[:, i] * n[:, j] * w / (z * (z - 1))
                for (i, j), w in zip(BONDS, binary_scale())
            )
        elif term == "charge":
            a += transfer(n)[0]
        elif term == "vib":
            pass
        elif term in ["vector", "uniform"]:
            a -= 0.5 * EH * e2 * (alpha if term == "vector" else AF.mean())
        else:
            raise ValueError(term)
    pure = np.array([a[np.argmax(col)] for col in n.T])
    return a - f @ pure


@lru_cache(256)
def energies(z, key, t):
    octa = "vector" in key or "uniform" in key
    n, ld, _ = states(z, octa)
    a = static(z, key, octa)
    e = np.stack([a, a, np.zeros_like(a)])
    if "vib" in key:
        e += vib(n, t) - vib(z * np.eye(4), t) @ (n / z).T
    return n, ld, e


@dataclass(frozen=True)
class Law:
    key: str
    z: int = 6
    mode: str = "balance"
    weighted: bool = False

    @property
    def label(self):
        return f"{self.key}_{self.z}_{self.mode}" + ("_cn" if self.weighted else "")


def population(n, ld, e, p, t, mode):
    """Solve the conservation equations in log fugacity coordinates."""
    z = n[0].sum()
    rt = R * t
    logp = np.log(p)
    prior = ld + n @ logp
    base = prior - e / rt
    if mode == "random":
        return np.exp(prior), None, None
    d = np.zeros(len(p))
    pivot = p.argmax()
    j = np.arange(len(p)) != pivot
    b = n[:, j] - z * p[j]

    def eval_dual(v):
        log_weight = base + b @ v
        shift = log_weight.max()
        w = np.exp(log_weight - shift)
        return w / w.sum(), shift + np.log(w.sum())

    prob, obj = eval_dual(d[j])
    if mode == "free":
        return prob, obj, d
    assert mode == "balance"
    if len(p) == 1:
        return prob, obj, d
    for _ in range(100):
        g = prob @ b
        if np.max(abs(g) / p[j]) < 2e-11:
            return prob, obj, d
        a = b - g
        cov = (a.T * prob) @ a
        step = np.linalg.solve(cov, g)
        step /= max(1, np.max(abs(step)) / 3)
        for _ in range(40):
            w, y = eval_dual(d[j] - step)
            if y <= obj - 1e-4 * (step @ g) + 2e-14 * (1 + abs(obj)):
                break
            step *= 0.5
        else:
            raise ArithmeticError("dual line search")
        d[j] -= step
        prob, obj = w, y
    raise ArithmeticError((t, p, mode, g))


def shell(law, x, t, details=False):
    # Gradient entries are defined only on the active face.
    z = law.z
    j = x > 0
    weights = CN if law.weighted else np.ones(4)
    w = weights[j] / (weights @ x)
    p = x[j] * w
    counts, ld, ener = energies(z, law.key, float(t))
    i = counts[:, ~j].sum(1) == 0
    n = counts[i][:, j]
    e, h, cp = ener[:, i]
    prob, obj, d = population(n, ld[i], e, p, t, law.mode)
    mean = prob @ n
    if details:
        return n, prob, p, e
    enthalpy = prob @ h
    cv = prob @ cp
    if law.mode == "random":
        g = prob @ e
        grad = ((prob * e) @ n) / p
    else:
        g = -R * t * obj
        grad = R * t * (z * d if law.mode == "balance" else -mean / p)
        residual = h - enthalpy
        if law.mode == "balance" and len(p) > 1:
            a = n[:, :-1] - mean[:-1]
            b = a.T * prob
            residual -= a @ np.linalg.solve(b @ a, b @ residual)
        cv += prob @ residual**2 / (R * t * t)
    dx = np.zeros(4)
    dx[j] = w * (grad - p @ grad)
    return np.array([g, enthalpy, cv]), dx


def correction(law, x, t, projection="kohler"):
    """Return G,H,Cp and partial molar Gibbs shifts on the active face."""
    if law is None:
        return np.zeros(3), np.zeros(4)
    y, dx = shell(law, x, t)
    for i, j in BONDS:
        if min(x[i], x[j]) <= 0:
            continue
        k = [i, j]
        u = np.zeros(4)
        s = x[i] + x[j]
        if projection == "kohler":
            u[k] = x[k] / s
            f = s * s
            df = np.full(2, 2 * s)
            du = np.array([u[j], -u[i]]) / s
        else:
            assert projection == "muggianu"
            u[k] = x[k] + (1 - s) / 2
            f = x[i] * x[j] / (u[i] * u[j])
            du = np.array([0.5, -0.5])
            df = f * (1 / x[k] - du * (1 / u[i] - 1 / u[j]))
        b, db = shell(law, u, t)
        y -= f * b
        dx[k] -= df * b[0] + f * (db[i] - db[j]) * du
    return y, y[0] + dx - x @ dx
