"""Orientational response to a local field and cooperative longitudinal distortions."""

from functools import lru_cache
import numpy as np
from scipy.optimize import root, brentq
from scipy.special import logsumexp, roots_jacobi
from base import R, H0, GB, HOT, TB, TE, save, vib
from contact import calibrate, Kernel
from ternary import Mixture, FIELDS
from binary import score, SCORES


def langevin(x):
    if abs(x) < 0.01:
        y = x * x
        return (
            x * (1 / 3 - y / 45 + 2 * y**2 / 945 - y**3 / 4725),
            1 / 3 - y / 15 + 2 * y * y / 189 - y**3 / 675,
            y * (1 / 6 - y / 180 + y * y / 2835 - y**3 / 37800),
        )
    return 1 / np.tanh(x) - 1 / x, 1 / x**2 - 1 / np.sinh(x) ** 2, np.log(np.sinh(x) / x)


def mean(h, J, T):
    a, b = h / T, J / T
    m = brentq(lambda z: z - langevin(a + b * z)[0], 0.0, 1.0, xtol=1e-15)
    v = a + b * m
    _, f, l = langevin(v)
    return np.array(
        [
            R * (-T * l + 0.5 * J * m * m),
            -R * (h * m + 0.5 * J * m * m),
            R * v * v * f / (1 - b * f),
            m,
            m * m,
            1 - b * f,
        ]
    )


@lru_cache(None)
def sphere(dim, order):
    if dim == 1:
        return np.array([-1.0, 1.0]), np.log([0.5, 0.5])
    u, w = roots_jacobi(order, (dim - 3) / 2, (dim - 3) / 2)
    return u, np.log(w / w.sum())


def state(z, h, J, t, dim=3, order=20, full=True):
    if z == 0 and dim == 3:
        return mean(h, J, t)
    u, w = sphere(dim, order)
    a, b = h / t, J / t
    if z == 0:

        def avg(m):
            v = w + (a + b * m) * u
            return u @ np.exp(v - logsumexp(v))

        m = brentq(lambda r: r - avg(r), 0.0, 1.0, xtol=1e-15)
        logz = logsumexp(w + (a + b * m) * u)
        dt = (u * u) @ np.exp(w + (a + b * m) * u - logz) - m * m
        return np.array(
            [
                R * t * (0.5 * b * m * m - logz),
                -R * (h * m + 0.5 * J * m * m),
                R * (a + b * m) ** 2 * dt / (1 - b * dt),
                m,
                m * m,
                1 - b * dt,
            ]
        )
    k = b / z
    prod = np.outer(u, u)
    W = np.exp(k * prod)

    # A normalized cavity distribution p. The marginal is p times Wp.
    # Start from full positive field and solve the log-message fixed point.
    def calc(y):
        v = w + a * u + (z - 1) * y
        v -= v.max()
        p = np.exp(v)
        p /= p.sum()
        d = W @ p
        L = np.log(d)
        return L - y, p, d

    def jac(p, d):
        return (W / d[:, None] - 1) * p

    y = k * u
    for _ in range(50):
        delta, p, d = calc(y)
        if max(abs(delta)) < 5.0e-14:
            break
        y += delta
    else:
        for _ in range(15):
            delta, p, d = calc(y)
            if max(abs(delta)) < 5.0e-14:
                break
            y += np.linalg.solve(np.eye(len(p)) - (z - 1) * jac(p, d), delta)
        else:
            raise ArithmeticError((z, h, J, t, dim))
    lr = p @ d
    pp = np.outer(p, p) * W / lr
    m = (p * d) @ u / lr
    edge = np.sum(prod * pp)
    phi = logsumexp(w + a * u + z * y) - z / 2 * np.log(lr)
    g, H = -R * t * phi, -R * (h * m + 0.5 * J * edge)
    if not full:
        return np.array([g, H, np.nan, m, edge, np.nan])
    B = jac(p, d)
    L = np.eye(len(p)) - (z - 1) * B
    dy = np.linalg.solve(L, a * (B @ u) + k * ((prod * W) @ p) / d)
    s = a * u + (z - 1) * dy
    v = k * prod + s[:, None] + s[None, :]
    dpp = pp * (v - np.sum(v * pp))
    cp = R * (a * dpp.sum(axis=0) @ u + 0.5 * b * np.sum(prod * dpp))
    # For constant modes the eigenvalue is zero. Other eigenvalues equal
    # the nontrivial eigenvalues of the reversible conditional kernel.
    gap = 1 - (z - 1) * np.max(np.linalg.eigvals(B).real)
    return np.array([g, H, cp, m, edge, gap])


def fit(z, dim=3, n=0, order=20, dh=0.0, hot=HOT, starts=None):
    v = np.array([vib(t, "V51", n) for t in [TB, 1176.0, 1360.0]])

    def error(x):
        h, J = 1000 * np.clip(x, 1.0e-6, 12.0)
        try:
            y = np.array([state(z, h, J, t, dim, order, False)[:2] for t in [TB, 1176.0, 1360.0]])
        except ArithmeticError:
            return [200.0, 200.0]
        if y[2, 1] > 0.0 or y[1, 1] > 0.0:
            return [100.0, 100.0]
        g, l, r = y + v[:, :2]
        return [(g[0] - l[1] - GB + H0 + dh) / TB, (r[1] - l[1]) / 184 - hot]

    solutions = []
    if starts is None:
        starts = [
            (0.65, 1.7),
            (0.32, 2.4),
            (0.06, 3.7),
            (1.2, 0.6),
            (0.2, 1.1),
            (0.9, 4.0),
            (0.02, 5.8),
        ]
    for s in starts:
        ans = root(error, s)
        if (
            min(ans.x) > 1.0e-6
            and max(ans.x) < 12
            and max(abs(np.array(ans.fun))) < 1.0e-7
            and all(np.linalg.norm(ans.x * 1000 - v) > 1.0e-4 for v in solutions)
        ):
            solutions.append(ans.x * 1000)
    return solutions


def model(z, h, J, dim=3, n=0, order=20, dh=0.0):
    def raw(t):
        return state(z, h, J, t, dim, order)[:3] + vib(t, "V51", n)

    u = H0 + dh - raw(1176.0)[1]

    @lru_cache(maxsize=1024)
    def f(t):
        return raw(t) + [u, u, 0.0]

    return f, u


def scan():
    rows = []
    a = calibrate()
    eta = 2 * np.arctanh(a) / np.log(4.1 / 3)
    for dim in [2, 3]:
        for z in [1, 2, 3, 4, 6, 8, 12, 24, 0]:
            for n in [0, 1, 2]:
                sols = fit(z, dim, n)
                if not sols:
                    rows.append(
                        [dim, z, n, 0, *[np.nan] * (5 + len(SCORES.split()) + len(FIELDS.split()))]
                    )
                for h, J in sols:
                    f, u = model(z, h, J, dim, n)
                    s = np.array([state(z, h, J, t, dim) for t in np.linspace(TE, 1360.0, 41)])
                    mismatch = np.max(
                        [
                            abs(state(z, h, J, t, dim, 36) - state(z, h, J, t, dim, 20))
                            for t in (TE, TB, 975.0, 1176.0, 1360.0)
                        ]
                    )
                    assert min(s[:, 3]) > 0 and min(s[:, -1]) > 0 and mismatch < 1.0e-5
                    rows.append(
                        [
                            dim,
                            z,
                            n,
                            len(sols),
                            h,
                            J,
                            u,
                            min(s[:, -1]),
                            mismatch,
                            *score(Kernel(f, a)),
                            *Mixture(f, eta).stats(),
                        ]
                    )
    save("orient", "dim z n count h J static min_gap mismatch " + SCORES + " " + FIELDS, rows)


if __name__ == "__main__":
    scan()
