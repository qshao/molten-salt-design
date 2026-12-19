"""Ideal association on neutral formula units with a background depending on totals."""

from functools import lru_cache
from itertools import combinations, product
from dataclasses import dataclass
import multiprocessing as mp
import os
import numpy as np
from scipy.optimize import root, brentq
from scipy.special import logsumexp
from ladder35 import R, save, ANIONS
from cage36 import tangent
from rubidium36 import polar, drives, mixed
from compatible36 import potential, state5
from audit36 import DATA, LAWS, ALL, MASKS, TAG
from fullbound36 import ORDER
from multi36 import U, T, pure_pressure, host
from ten36 import stats, COLUMNS
from dual36 import costs, IDS


@dataclass(frozen=True)
class Cluster:
    rule: str = "one"
    source: str = "none"
    slots: int = 1

    @property
    def key(self):
        return f"{self.rule}_{self.source}_{self.slots}"

    def __call__(self, s, a, x, t):
        return LAWS["C1"](s, a, x, t) + shift(self, s, a, x, t)[0]


@lru_cache(None)
def species(law, s, a):
    d, k, b, A, p, tm, h = polar(s, a)
    B = 6 * p / (1 - 0.5 * (b[:, None] + b[None, :]))
    counts = []
    heat = []
    lnw = []
    for tri in combinations(np.argsort(d), 3):
        i, j, m = tri
        if law.rule == "off":
            continue
        n = np.zeros(len(s))
        n[list(tri)] = 1.0
        best = max([i, m], key=lambda u: B[u, j] - A[u, j])
        if law.rule != "one":
            pos = {
                "short": i,
                "long": m,
                "bridge": j,
                "preferred": best,
                "large": m,
                "split": i,
            }[law.rule]
            n[pos] += 3 if law.rule == "large" else 1
            if law.rule == "split":
                n[m] += 1
        # One differential contact (or the full difference) per associated species.
        gap = {
            "none": 0.0,
            "share": A[i, m] / 6,
            "net": B[i, m] - A[i, m],
            "contrast": B[i, m] - B[i, j] - B[j, m],
            "field": B[i, m] / 6,
        }[law.source]
        counts.append(n)
        heat.append(-gap)
        lnw.append(np.log(law.slots))
    return np.array(counts).reshape(-1, len(s)), np.array(heat), np.array(lnw)


def solve(x, N, lnk):
    x = np.asarray(x, float)
    m = len(x)
    if len(N) == 0:
        return np.log(x), x, 1.0
    if len(N) == 1:
        n = N[0]
        r = n.sum() - 1.0
        # Solve in log distance to the limiting reactant for strong binding.
        top = np.min(x[n > 0] / n[n > 0])
        base = np.maximum(x - top * n, 0.0)

        def f(u):
            v = top * np.exp(-u)
            b = base + n * v
            return (
                np.log(top)
                + np.log(-np.expm1(-u))
                + r * np.log(1 - r * (top - v))
                - n @ np.log(b)
                - lnk[0]
            )

        u = brentq(f, 1.0e-32, max(60.0, lnk[0] + 20), xtol=1.0e-30)
        rem = top * np.exp(-u)
        free = base + n * rem
        extent = -top * np.expm1(-u)
        tot = 1.0 - r * extent
        return np.log(free / tot), np.r_[free, extent] / tot, tot
    M = np.vstack((np.eye(m), N))
    lnw = np.r_[np.zeros(m), lnk]

    def solve_pair(q):
        w = lnw + M @ q
        f = logsumexp(w)
        y = np.exp(w - f)
        b = y @ M
        size = b.sum()
        j = (M.T * y) @ M
        u = np.r_[f, (b - x * size)[:-1]]
        return u, np.vstack((b, (j - x[:, None] * j.sum(0))[:-1] - np.outer(u[1:], b)))

    guess = np.log(x)
    guess -= logsumexp(lnw + M @ guess) / N.sum(1).mean()
    z = root(solve_pair, guess, jac=True, tol=2.0e-11)
    if np.max(abs(z.fun)) > 1.0e-8:
        z = root(solve_pair, np.log(x), jac=True, method="lm", tol=1.0e-11)
    if np.max(abs(z.fun)) > 1.0e-8:
        raise ArithmeticError((x, N, lnk, z.fun))
    y = np.exp(lnw + M @ z.x)
    return z.x, y, 1 / (y @ M).sum()


def shift(law, s, a, x, t, full=False):
    x = np.asarray(x, float)
    N, h, r = species(law, s, a)
    logm, y, total = solve(x, N, r - h / (R * t))
    mu = R * t * (logm - np.log(x))
    if not full:
        return mu, y, total
    B = np.vstack([np.eye(len(x)), N])
    J = (B.T * y) @ B
    energy = np.r_[np.zeros(len(x)), h]
    # Jacobian of mu/(RT) in tangent directions of x at fixed T.
    inv = np.linalg.inv(J)
    v = inv @ x
    curv = (inv - np.outer(v, v) / (x @ v)) / total - np.diag(1 / x)
    # Fixed composition heat and derivative wrt inverse RT.
    avg = y @ energy
    hmix = total * avg
    q = B.T @ (y * energy)
    omega = inv @ q + v * (avg * total - x @ inv @ q) / (x @ v)
    cp = total * (y @ ((energy - B @ omega) ** 2)) / (R * t * t)
    return mu, y, total, hmix, cp, curv


def guard(law, s, a, x, t):
    q = state5(LAWS["C1"], s, a, x, t)
    D = tangent(x)
    # Add association Hessian in the same tangent frame as the reference.
    from rubidium36 import state_args
    from orientation36 import center

    d, k, eta, w, args, chi = state_args(s, a, "S")
    v = k * (d - x @ (k * d) / (x @ k))
    G = (
        w
        + sum(center(t, *z, False) for z in args)
        - eta * np.outer(v, v) / (x @ k)
        + potential(LAWS["C1"], s, a, x, True)[2]
    ) / (R * t) + chi
    result = shift(law, s, a, x, t, True)
    low = 1 + np.linalg.eigvalsh(D.T @ (G + result[-1]) @ D)[0]
    return low, q[3] + result[4], 1 - result[2] * np.sum(result[1][: len(x)])


def bound(i, law, dt):
    q = DATA[i]
    s, a, t, x = q.s, q.a, q.t + dt, np.array(q.x)
    name = ALL[law]
    mu = mixed(s, a, x, t, name)[0] if isinstance(name, str) else name(s, a, x, t)
    price = mu + costs(s, a, t)
    if a == "Cl" and "C" in s:
        from solids36 import trans

        price[s.index("C")] += max(0.0, trans(t))
    cap = x * np.exp(-price / (R * t))
    rows = []
    for j, k in enumerate(s):
        u = min(np.delete(x, j))
        for n in range(3, 16):
            # Each mixed cluster spends >=1 on each other species. If y_j
            # decreases, the most favorable stoichiometry has n-2 copies of j.
            v = min(u, x[j] / (n - 2))
            low = min(
                x[j],
                max(0.0, x[j] - (n - 2) * v) / (1 - (n - 1) * v)
                if (n - 1) * v < 1 - 1e-12
                else x[j],
            )
            pressure = R * t * np.log(low / cap[j]) if low > 0 else -np.inf
            rows.append(
                [
                    law,
                    i,
                    s,
                    a,
                    q.source,
                    t,
                    dt,
                    k,
                    x[j],
                    u,
                    cap[j],
                    n,
                    low,
                    price[j],
                    pressure,
                    int(low > cap[j]),
                ]
            )
    return rows


def phase(law, i):
    q = DATA[i]
    s, a, x = q.s, q.a, np.array(q.x)

    def inner(t):
        v = drives(s, a, law(s, a, x, t), t)
        return max((u, k) for k, u in v.items())

    low = 400.0
    if inner(low)[0] < 0 or inner(1550.0)[0] > 0:
        return np.nan, "no_root"
    t = brentq(lambda r: inner(r)[0], low, 1550.0, xtol=1.0e-7)
    return t, inner(t)[1]


def grid():
    for n in (3, 4, 5):
        for s0 in combinations(ORDER, n):
            s = "".join(s0)
            for a in ANIONS:
                parts = [np.ones(n) / n]
                if n == 3:
                    parts += [
                        np.diff([0, j, k, 5]) / 5
                        for j, k in combinations(range(1, 5), 2)
                    ]
                for t, x in product((500.0, 750.0, 950.0, 1400.0), parts):
                    yield s, a, x, t


LIB = [Cluster("off")] + [
    Cluster(q, c, n)
    for q, c, n in product(
        ("one", "short", "long", "preferred", "bridge", "large", "split"),
        ("none", "field", "share", "net", "contrast"),
        (1, 6),
    )
]
CASES = list(grid())
TASKS = [
    "triple",
    "rb_other",
    "quad",
    "INL",
    "transfer",
    "section_S5",
    "section_printed",
]
IDS_ALL = np.flatnonzero(np.logical_or.reduce([MASKS[k] for k in TASKS]))


def evaluate(law):
    cases = []
    err = np.full(len(TAG), np.nan)
    for i in IDS_ALL:
        q = DATA[i]
        t, k = phase(law, i)
        err[i] = t - q.t
        cases.append([law.key, i, q.id, q.tag, q.t, t, err[i], k])
    scores = [[law.key, k, *stats(err, MASKS[k])] for k in TASKS]
    states = np.array([guard(law, *v) for v in CASES])
    i = np.argmin(states[:, 0])
    s, a, x, t = CASES[i]
    p, d = pure_pressure("piecewise")
    u = law("LNKC", "F", host(U), T)
    y = np.exp(u[-1] / (R * T))
    extra = [
        law.key,
        len(CASES),
        states[i, 0],
        s,
        a,
        t,
        "/".join(map(str, x)),
        min(states[:, 1]),
        max(states[:, 2]),
        p * y + 2 * d * y * y,
    ]
    return cases, scores, extra


def main():
    rows = [
        row
        for i in IDS
        for m in ["S", "C1", "C3", "Cinf", "SP"]
        for dt in [0.0, 10.0, 20.0, 40.0, 60.0]
        for row in bound(i, m, dt)
    ]
    save(
        "cluster_limits",
        "law id s a source T extra ion x least max_free size min_free drive min_drive fails",
        rows,
    )
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        results = pool.map(evaluate, LIB, chunksize=1)
    save(
        "cluster_points",
        "law id key tag target calc error solid",
        [v for rows, _, _ in results for v in rows],
    )
    save(
        "cluster_scores",
        "law group " + COLUMNS,
        [v for _, rows, _ in results for v in rows],
    )
    save(
        "cluster_guard",
        "law cases curvature s a T x cp_min max_bound pressure",
        [r[-1] for r in results],
    )


if __name__ == "__main__":
    main()
