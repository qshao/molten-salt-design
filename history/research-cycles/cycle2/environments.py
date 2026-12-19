"""Distinct harmonic environments in the shared halide neighborhood.

The thermal derivative uses a Cauchy contour applied only to the scalar local
free energy. Analytic composition derivatives include the occupancy response.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
import numpy as np

from context41 import R, matrices, V12, C1
from surfaces import Derivative, add_radial, interaction
from curvature40 import extend
from rubidium36 import polar
from volume36 import params

CODES = {a: extend(a, "extrapolate") for a in ("F", "Cl")}
TRIALS = ["none", "diff", "assign", "three"]
SIZES = [1, 6, 12]


@lru_cache(None)
def data(s, a):
    d, k, beta, A, p, tm, h = polar(s, a)
    v = 1 / k
    C = matrices(C1, s, a)
    triples = []
    for idx in combinations(range(len(s)), 3):
        ids = sorted(idx, key=lambda j: d[j])
        key = "".join(s[i] for i in ids)
        if len(set(key)) == 3:
            triples.append((tuple(ids), params(V12, key, a)[1][0], CODES[a][key, a]))
    return d, v, tm, C, triples


@lru_cache(None)
def ratios(s, a, thermal):
    d, v, tm, _, _ = data(s, a)
    if not thermal:
        v = v * tm
    Q = v[:, None] + v[None, :]
    root = (4 * v[:, None] * v[None, :] / Q**2) ** 0.25
    gap = (d[:, None] - d[None, :]) ** 2 / (4 * R * Q)
    return np.log(root), gap


def kernel(s, a, t, z, thermal):
    r, h = ratios(s, a, thermal)
    return np.exp(z * (r - h / (t if thermal else 1.0)))


def repeats(K, ids, code, rule):
    if code == "none" or rule == "none":
        return 0.0, None, False
    if code[0] == "b":
        return np.log(6 / int(code[1])), None, False
    i, j = ids[int(code[1])], ids[int(code[2])]
    if rule == "diff":
        u = K[i] - K[j]
    elif rule == "assign":
        u = (K[i] - K[j]) / (2 - K[i] - K[j])
    elif rule == "three":
        k = next(v for v in ids if v not in (i, j))
        b, c = 1 - K[i], 1 - K[j]
        a = 1 - K[k]
        u = (c - b) * a / (b * c + (b + c) * a)
    else:
        raise ValueError(rule)
    return 0.0, u, code[0] == "m"


def local(s, a, x, t, z, thermal, rule, det=True, grad=True, raw=False, flags=None):
    _, _, _, C, triples = data(s, a)
    n = len(x)
    K = kernel(s, a, t, z, thermal)
    dtype = K.dtype
    fb, fo, fd, fr = (not raw, not raw, det, not raw) if flags is None else flags
    g = 0.0
    h = np.zeros((n, n), dtype=dtype)
    v = np.zeros(n, dtype=dtype)
    eye = np.eye(n)

    def product3(p, J, dd, i, j, k):
        f = p[i] * p[j] * p[k]
        if not grad:
            return f, None, None
        g = J[i] * p[j] * p[k] + J[j] * p[i] * p[k] + J[k] * p[i] * p[j]
        u = (
            np.outer(J[i], J[j]) * p[k]
            + np.outer(J[i], J[k]) * p[j]
            + np.outer(J[j], J[k]) * p[i]
        )
        H = u + u.T
        if dd is not None:
            H += dd[i] * p[j] * p[k] + dd[j] * p[i] * p[k] + dd[k] * p[i] * p[j]
        return f, g, H

    # Split a third draw between the two endpoints of the binary interaction.
    for i, j in combinations(range(n), 2):
        if s[i] == s[j]:
            continue
        if not fb:
            c = C[i, j] * eye[i] + C[j, i] * eye[j]
        else:
            q = (1 - K[j]) / (2 - K[i] - K[j])
            c = C[i, j] * q + C[j, i] * (1 - q)
        y = c @ x
        g += x[i] * x[j] * y
        if grad:
            b = eye[i] * x[j] + eye[j] * x[i]
            v += c * (x[i] * x[j]) + y * b
            B = np.outer(b, c)
            h += B + B.T
            h[i, j] += y
            h[j, i] += y
    # Allocate neighborhood occupancy without double counting split labels.
    physical = K
    if not fo:
        K = np.eye(n)
    u = K @ x
    n0 = V12.n
    e = np.exp(-n0 * u)
    small = np.abs(n0 * u) < 1.0e-3
    den = np.where(small, 1.0, u)
    f = -np.expm1(-n0 * u) / den
    if small.any():
        # Removable singularity on a face without neighbors in K.
        from math import factorial

        def limits(order):
            return (
                (-n0) ** order
                * n0
                * sum(
                    (-n0 * u[small]) ** j / (factorial(j) * (j + order + 1))
                    for j in range(7)
                )
            )

        f[small] = limits(0)
    occ = x * f
    if grad:
        df = (n0 * e - f) / den
        ddf = (-(n0**2) * e - 2 * df) / den
        if small.any():
            df[small], ddf[small] = limits(1), limits(2)
        J = np.diag(f) + (x * df)[:, None] * K
        r = eye[:, :, None] * K[:, None, :]
        DD = (r + r.transpose(0, 2, 1)) * df[:, None, None] + (
            (x * ddf)[:, None, None] * K[:, :, None] * K[:, None, :]
        )
    else:
        J = DD = None
    K = physical if fd else np.eye(n)
    Z = 1.0
    D = np.zeros(n, dtype=dtype)
    H = np.zeros((n, n), dtype=dtype)
    for idx, w, code in triples:
        i, j, k = idx
        a1, b1, c1 = K[i, j], K[i, k], K[j, k]
        volume = 1 - (a1 * a1 + b1 * b1 + c1 * c1) + 2 * a1 * b1 * c1 if fd else 1.0
        y, u1, u2 = product3(occ, J, DD, *idx)
        Z += w * volume * y
        if grad:
            D += w * volume * u1
            H += w * volume * u2
        if rule == "none" or code == "none":
            continue
        const, u, even = repeats(physical if fr else np.eye(n), idx, code, rule)
        f, dx, dxx = product3(x, eye, None, *idx)
        c = 6 * R * t * volume
        if u is None:
            b = const
        else:
            q = u @ x
            b = -np.log(np.cosh(q)) if even else q
        g += c * f * b
        if grad:
            v += c * b * dx
            h += c * b * dxx
            if u is not None:
                du = -np.tanh(q) * u if even else u
                v += c * f * du
                B = np.outer(dx, du)
                h += c * (B + B.T)
                if even:
                    h -= c * f * np.outer(u, u) / np.cosh(q) ** 2
    g -= R * t * np.log(Z) / V12.share
    if not grad:
        return g
    v -= R * t * D / (Z * V12.share)
    h -= R * t * (H / Z - np.outer(D / Z, D / Z)) / V12.share
    return g, v, h


def caloric(f, t, N=8, step=0.006):
    # Taylor coefficients by circular quadrature. For real coefficients the
    # samples on the lower half of the circle are conjugates.
    w = np.exp(2j * np.pi * np.arange(N) / N)
    delta = t * step
    G = np.array([f(t + delta * z) for z in w[: N // 2 + 1]])
    G = np.r_[G, G[-2:0:-1].conj()]
    d = G - G.mean()
    return np.mean(d / w).real / delta, 2 * np.mean(d / w**2).real / delta**2


@dataclass(frozen=True)
class Neighborhood:
    z: int
    thermal: bool
    rule: str
    determinant: bool = True
    raw: bool = False

    def part(self, s, a, x, t, grad=True):
        return local(
            s,
            a,
            x,
            t,
            self.z,
            self.thermal,
            self.rule,
            self.determinant,
            grad,
            self.raw,
        )

    def state(self, s, a, x, t, heat=True):
        x = np.asarray(x)
        d, k, eta, w, h, cp = interaction(s, a, t)
        G = x @ w @ x / 2
        base = Derivative(G, w @ x, w, x @ h @ x / 2, x @ cp @ x / 2) + add_radial(
            x, k, d, eta
        )
        if len(x) == 1:
            return base
        g, v, H = self.part(s, a, x, t)
        he = ce = 0.0
        if heat:
            if self.thermal and len(x) > 2 and not self.raw:
                dt, dtt = caloric(lambda T: self.part(s, a, x, T, False), t)
                he, ce = g - t * dt, -t * dtt
            else:
                # Blocking is the sole energy outside the thermal state
                # count for a frozen kernel. Extract by extrapolation.
                he = 2 * g - self.part(s, a, x, 2 * t, False)
        return base + Derivative(g, v, H, he, ce)

    def __call__(self, s, a, x, t):
        x = np.asarray(x)
        return self.state(s, a, x, t, False).mu(x) + R * t * np.log(x)


def catalog():
    models = {}
    for thermal, z, rule in product([False, True], SIZES, TRIALS):
        tag = ("T" if thermal else "M") + str(z) + "_" + rule
        models[tag] = Neighborhood(z, thermal, rule)
    models["no_det"] = Neighborhood(6, True, "three", False)
    models["label"] = Neighborhood(6, False, "three", False, True)
    return models


if __name__ == "__main__":
    from context41 import MODEL, DATA, IDS

    base = catalog()["label"]
    for i in IDS:
        q = DATA[i]
        x = np.array(q.x)
        assert np.max(abs(base(q.s, q.a, x, q.t) - MODEL(q.s, q.a, x, q.t))) < 1e-7
    print("Archived closure", len(IDS))
