"""Composition-conserving shell statistics, direct solution in log activities."""

from itertools import product
from dataclasses import dataclass
from functools import lru_cache
from math import factorial
import numpy as np
from context42 import OUT, save, R, Model, V12, DATA, fmt
from surfaces import Derivative
from volume36 import params


@lru_cache(None)
def counts(s, a, n):
    N = len(s)
    J, w = params(V12, s, a)
    terms = np.array([k for k in product(range(n + 1), repeat=N) if sum(k) == n], float)
    act = np.array([1 + sum(w[(J @ (k > 0)) == 3]) for k in terms])
    logs = np.log(
        act
        * factorial(n)
        / np.prod(
            np.array([factorial(i) for i in range(n + 1)], float)[terms.astype(int)],
            axis=1,
        )
    )
    return terms, logs


@lru_cache(None)
def terms(s, a):
    J, w = params(V12, s, a)
    return J, w, tuple(tuple(np.flatnonzero(row)) for row in J)


def p_moments(s, a, n, logp):
    # Weighted Poisson partition with independent unweighted means λ.
    J, w, I = terms(s, a)
    lam = n * np.exp(logp)
    u = -np.expm1(-lam)
    e = np.exp(-lam)
    p = w * np.prod(np.where(J, u, 1.0), axis=1)
    z = 1 + sum(p)
    # Logarithmic derivatives, including the Poisson normalization.
    c = J * (lam * e / u)
    m = (p @ c) / z
    S = (c.T * p) @ c / z
    np.fill_diagonal(S, (1 - lam) * m)
    return sum(lam) + np.log(z), lam + m, np.diag(lam) + S - np.outer(m, m)


def f_moments(s, a, n, logp):
    k, z = counts(s, a, n)
    v = k @ logp + z
    m = v.max()
    weights = np.exp(v - m)
    norm = weights.sum()
    weights /= norm
    mean = weights @ k
    y = k - mean
    return m + np.log(norm), mean, (y.T * weights) @ y


@lru_cache(32000)
def solution(s, a, x, kind, balanced):
    x = np.array(x)
    assert np.min(x) > 0 and abs(sum(x) - 1.0) < 1.0e-9
    dim = len(x)
    n = 6 if kind == "F6" else 12
    fixed = kind[0] == "F"
    r = np.log(x)
    delta = np.zeros(dim)
    inds = np.arange(dim)
    if fixed:
        inds = np.delete(inds, np.argmax(x))
    o = np.ix_(inds, inds)
    obs = f_moments if fixed else p_moments
    # Natural parameter tilt. The omitted coordinate fixes the irrelevant
    # common potential of a fixed-size neighborhood.
    z, mean, C = obs(s, a, n, r)
    g0 = (0 if fixed else n) - z
    for step in range(40):
        error = n * x - mean
        merit = np.max(abs(error) / (n * x))
        if not balanced or merit < 2.0e-12:
            break
        direction = np.zeros(dim)
        direction[inds] = np.linalg.solve(C[o], error[inds])
        scale = min(1.0, 1.5 / np.max(abs(direction)))
        for _ in range(35):
            d1 = delta + direction * scale
            z1, v1, C1 = obs(s, a, n, r + d1)
            if np.max(abs(n * x - v1) / (n * x)) < merit or scale < 1.0e-9:
                break
            scale *= 0.5
        delta = d1
        z, mean, C = z1, v1, C1
    else:
        raise RuntimeError((s, a, x, kind, step, merit))
    g = n * x @ delta - z + (0 if fixed else n)
    if balanced:
        der = n * delta
        H = np.diag(-n / x)
        H[o] += n * n * np.linalg.inv(C[o])
        assert g >= g0 - 1.0e-9 and g < 1.0e-9
    else:
        der = -mean / x
        H = np.diag(mean / x**2) - C / np.outer(x, x)
    st = Derivative(g, der, H, 0.0, 0.0) * (1.0 / V12.share)
    p = np.exp(r + delta)
    if fixed:
        p /= sum(p)
    return st, p, mean / n, g0 / V12.share, step, merit


@dataclass(frozen=True)
class Law:
    kind: str
    balanced: bool
    repeat: bool

    def state(self, s, a, x, t):
        x = np.asarray(x)
        keep = ("radial", "block", "symbol") if self.repeat else ("radial", "block")
        q = Model(keep=keep).state(s, a, x, t)
        if len(s) < 3:
            return q
        opt = solution(s, a, tuple(x), self.kind, self.balanced)[0]
        return q + opt * (R * t)

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


def catalog42():
    return {
        f"{kind}_{'bal' if b else 'free'}_{'rep' if r else 'bare'}": Law(kind, b, r)
        for kind, b, r in product(["P12", "F6", "F12"], [False, True], [True, False])
    }


def endpoints42():
    import physical_screen

    physical_screen.OUT = OUT
    ms = catalog42()
    rows = physical_screen.screen(ms, "balance_")
    for v in rows:
        if v["W"] == 2500:
            print(v["model"], [round(v[k], 1) for k in ["D517", "D523", "D524", "gap"]])
    details = []
    for i in [13, 517, 521, 523, 524, 751, "D17"]:
        if i == "D17":
            s, a, x, t = "LNC", "F", np.array([0.21, 0.40, 0.39]), 1037.3
        else:
            q = DATA[i]
            s, a, x, t = q.s, q.a, np.array(q.x), q.t
        for tag, m in ms.items():
            st, p, z, g0, it, e = solution(s, a, tuple(x), m.kind, m.balanced)
            details.append(
                dict(
                    id=i,
                    model=tag,
                    T=t,
                    system=s + "-" + a,
                    x=fmt(x),
                    p=fmt(p),
                    occupancy=fmt(z),
                    iterations=it,
                    relative_mismatch=e,
                    change_G=R * t * (st.g - g0),
                    extra_g=R * t * st.g,
                    partial=fmt(R * t * st.mu(x)),
                )
            )
    save(OUT / "population.csv", details)


if __name__ == "__main__":
    endpoints42()
