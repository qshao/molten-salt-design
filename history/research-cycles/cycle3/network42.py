"""A compact quasichemical network for LiCl-NaCl-KCl. Excess quantities in SI."""

from itertools import combinations
from functools import lru_cache
from dataclasses import dataclass
import numpy as np
from context42 import R
from surfaces import Derivative
from chloride_phase42 import MODELS

# first pair species i always comes before j in LNK order.
# [D0,Di,Dj] each reads intercept + slope*T.
INPUTS = {
    "LN": [(-1562, 0.2), (0, 0), (0, 0)],
    "LK": [(-4884.6, 1.1), (-864.7, -0.3805), (-1147.3, 1.5416)],
    "NK": [(-695.5, 0), (-67, 0), (0, 0)],
}


@lru_cache(None)
def maps(s, kind, tri):
    n = len(s)
    edges = list(combinations(range(n), 2))
    I = np.eye(n + len(edges))
    X = I[:n]
    V = I[n:]
    A = X.copy()
    for (i, j), v in zip(edges, V):
        A[i] -= v
        A[j] -= v
    P = np.vstack([A, V])
    factor = np.r_[np.ones(n), 2 * np.ones(len(edges))]
    m = []
    for (i, j), v in zip(edges, V):
        p = s[i] + s[j]
        a, b, c = np.array(INPUTS[p], float)
        if kind in ["freeze", "enthalpy", "thermal"] and p == "LK":
            t0 = 0 if kind == "enthalpy" else 627.15
            e = (b + c) @ np.array([1.0, t0]) / 2
            o = (b - c) @ np.array([1.0, t0]) / 2
            b = np.array([e, o / t0]) if kind == "thermal" else np.array([e + o, 0.0])
            c = np.array([e, -o / t0]) if kind == "thermal" else np.array([e - o, 0.0])
        elif kind in ["center", "odd", "freeze", "enthalpy", "thermal"]:
            a = a + 0.25 * (b + c)
        if kind == "odd" and p == "LK":
            b, c = 0.5 * (b - c), 0.5 * (c - b)
        elif kind != "full" and not (
            kind in ["freeze", "enthalpy", "thermal"] and p == "LK"
        ):
            b = np.zeros(2)
            c = np.zeros(2)
        d = -2900 * X[0] if tri and p == "NK" and n == 3 else np.zeros(n + len(edges))
        m.append((v, a, np.outer(b, A[i]) + np.outer(c, A[j]), A[i] + A[j] + 2 * v, d))
    return P, factor, X, m, np.array(edges)


def terms(a, z, t, cp=False):
    P, weights, X, co, edges = a
    n = len(X)
    x = z[:n]
    y = P @ z
    # dimensionless relative entropy of a symmetric directed pair vs x outer x
    l = np.log(y)
    H = R * t * ((P.T * (weights / y)) @ P - 2 * (X.T / x) @ X)
    w = R * t * ((weights * (l + 1)) @ P - 2 * (np.log(x) + 1) @ X)
    g = R * t * ((weights * l) @ y - 2 * np.log(x) @ x)
    h = 0.0
    grad = np.zeros_like(z)
    for v, a0, B, D, third in co:
        v0 = v @ z
        f = D @ z
        b = B[0] + t * B[1]
        chi = b @ z / f
        E = a0[0] + t * a0[1] + chi + third @ z
        dh = (b - chi * D) / f
        u = third + dh
        hx = v - v0 * D / f
        t1 = np.outer(hx, dh) + np.outer(v, third)
        H += t1 + t1.T
        g += v0 * E
        w += E * v + v0 * u
        if cp:
            a1 = B[0] @ z / f
            e = a0[0] + a1 + third @ z
            h += v0 * e
            grad += e * v + v0 * (third + (B[0] - a1 * D) / f)
    return g, w, H, h, grad


@dataclass(frozen=True)
class Network:
    kind: str
    tri: bool

    def solve(self, s, x, t):
        x = np.asarray(x)
        n = len(x)
        assert min(x) > 0 and abs(x.sum() - 1) < 1e-9
        a = maps(s, self.kind, self.tri)
        P, _, _, _, ij = a
        z = np.r_[x, x[ij[:, 0]] * x[ij[:, 1]]]
        for it in range(40):
            g, w, H, _, _ = terms(a, z, t)
            V = H[n:, n:]
            r = w[n:]
            if np.max(abs(r)) < 2e-7:
                break
            if np.max(abs(r)) < 1e-3 and it > 12:
                break
            d = np.linalg.solve(V, r)
            step = min(1.0, 0.80 / np.max(P[:, n:] @ d / (P @ z)))
            z[n:] -= step * d
        else:
            raise ArithmeticError((s, x, t, r, z))
        g, w, H, h, grad = terms(a, z, t, True)
        B = H[:n, n:]
        V = H[n:, n:]
        assert np.linalg.eigvalsh(V).min() > 0
        hes = H[:n, :n] - B @ np.linalg.solve(V, B.T)
        cp = grad[n:] @ np.linalg.solve(V, grad[n:]) / t
        return Derivative(g, w[:n], hes, h, cp) * 3, z, w[n:], V

    def state(self, s, a, x, t):
        assert a == "Cl"
        return self.solve(s, x, t)[0]

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


NET = {
    k + str(int(f)): Network(k, f)
    for k in ["full", "lead", "center", "odd", "freeze", "enthalpy", "thermal"]
    for f in [False, True]
}
MODELS.update(NET)

if __name__ == "__main__":
    for n, law in NET.items():
        x = np.array([0.55, 0.08, 0.37])
        t = 620.0
        g, z, r, V = law.solve("LNK", x, t)
        print(
            n,
            np.round(z, 5),
            round(g.g, 2),
            round(g.enthalpy, 2),
            round(g.cp, 4),
            np.round(g.mu(x)),
        )
