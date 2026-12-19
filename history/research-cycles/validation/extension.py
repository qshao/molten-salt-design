"""Boundary-preserving local branches tested on LKC. Diagnostic, no predictive status."""

from itertools import combinations
import numpy as np
import pandas as pd
from scipy.optimize import linprog, brentq
from scipy.special import rel_entr, xlogy, softmax
from audit import DATA, R, OUT, p, d, drive
from audit import interaction, matrices, C1, costs
from scipy.special import logsumexp

S = "LKC"


def build(ids, c=0.38, margin=9.5, low=True, lam=0, z=-0.2):
    vec = np.array([1.0, z, 0])
    X = np.array([DATA[i].x for i in ids])
    n = len(ids)
    E = np.eye(n * 3 + 1)
    D = E[:-1].reshape(n, 3, -1)
    gap = E[-1]
    rows = []

    def add(a, b):
        rows.append((a, b))

    def constrain(j, t, key, u, sign):
        x = X[j]
        w = {"L": [1, 0, 0], "K": [0, 1, 0], "LC": [0.5, 0, 0.5], "KC": [0, u, 1 - u]}[
            key
        ]
        mu = p(S, x, t)
        if key == "KC":
            base = w @ (mu + d(S, t)) - 10448 * u / (R * t) - xlogy(w, w).sum()
        else:
            base = drive(S, mu, t)[key]
        add(sign * (w @ D[j]) + gap, -sign * base)

    for j, i in enumerate(ids):
        x = X[j]
        t = DATA[i].t
        add(-x @ D[j] + gap, 0.0)
        for k, y in enumerate(X):
            if j != k:
                add(
                    x @ (D[k] - D[j]) + gap,
                    c * rel_entr(x, y).sum() + lam / 2 * ((x - y) @ vec) ** 2,
                )
        for k, other in combinations(range(3), 2):
            for u in np.linspace(0, 1, 9):
                y = np.eye(3)[k] * u + np.eye(3)[other] * (1 - u)
                add(y @ D[j] + gap, c * rel_entr(y, x).sum())
        if i == 14:
            v = d(S, t)
            q = np.array(
                [-v[0], -v[1], 2 * (-22300 + 18.011 * t) / (R * t) + v[0]]
            ) - p(S, x, t)
            for a, b in zip(D[j], q):
                add(a, b)
                add(-a, -b)
            continue
        for key in ["L", "K", "LC"]:
            constrain(j, t + margin, key, 0, 1)
        for u in np.linspace(0, 0.25, 9):
            constrain(j, t + margin, "KC", u, 1)
        if low:
            key = (
                "KC" if i <= 729 or i >= 746 else "LC" if i <= 734 or i >= 740 else "L"
            )
            T = t - margin
            v = p(S, x, T) + d(S, T)
            u = min(0.25, 1 / (1 + np.exp(v[2] - v[1] + 10448 / (R * T))))
            constrain(j, T, key, u, -1)
    for _ in range(40):
        A, b = zip(*rows)
        res = linprog(
            -gap,
            A_ub=A,
            b_ub=b,
            bounds=(None, None),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-10,
                "dual_feasibility_tolerance": 1e-10,
            },
        )
        assert res.success
        Q = res.x[:-1].reshape(n, 3)
        g = res.x[-1]
        if g <= 0:
            return g, None
        for j, (x, q) in enumerate(zip(X, Q)):
            for k, other in combinations(range(3), 2):
                ix = [k, other]
                y = softmax(np.log(x[ix]) + q[ix] / c) @ np.eye(3)[ix]
                if y @ q - c * rel_entr(y, x).sum() > -g + 1e-9:
                    add(y @ D[j] + gap, c * rel_entr(y, x).sum())
            if ids[j] == 14:
                continue
            T = DATA[ids[j]].t + margin
            v = p(S, x, T) + q + d(S, T)
            u = min(0.25, 1 / (1 + np.exp(v[2] - v[1] + 10448 / (R * T))))
            if drive(S, p(S, x, T) + q, T)["KC"] > -g + 1e-9:
                constrain(j, T, "KC", u, 1)
        if len(rows) == len(A):
            return g, Q
    raise ArithmeticError


C = 0.38
V = np.array([1.0, -0.2, 0])
LAM = 3.8
WIDTH = 3e-5
GROUP = {"8a": list(range(722, 737)), "8b": list(range(737, 749))}
ALL = [14] + GROUP["8a"] + GROUP["8b"]


def field(x, X, Q):
    # Homogeneous gradients of branches and their regularized maximum.
    dx = (x - X) @ V
    G = Q - C * np.log(x / X) - LAM * dx[:, None] * V
    f = Q @ x - C * (np.log(x / X) @ x) - LAM * dx**2 / 2
    G = G + (f - G @ x)[:, None]
    f = np.r_[0, f]
    G = np.vstack((np.zeros(3), G))
    gap = np.diff(np.sort(f)[-2:])[0]
    if gap >= WIDTH:
        return G[np.argmax(f)], gap
    delta = (f - f.max()) / WIDTH
    s = brentq(lambda a: np.sum(np.maximum(delta + a, 0) ** 2) - 1, 0, 1)
    u = np.maximum(delta + s, 0) ** 2
    return u @ G + (2 * WIDTH / 3) * (1 - np.sum(u**1.5)), gap


def heat(x, q):
    # Fixed x, every T in [650,950]. Increasing pair H and pure fusion H.
    dm, k, eta, *_ = interaction(S, "F", 650)
    radial = eta / 2 * k * (dm - x @ (dm * k) / (x @ k)) ** 2
    A = matrices(C1, S, "F")
    g = (x * x) @ A @ x
    block = 2 * x * (A @ x) + (x * x) @ A - 2 * g
    _, h, _, c, e, f = costs.__globals__["standard"](S, "F")
    assert np.all(-2 * c * 950 - e > 0) and max(f) <= 0
    values = []
    inactive = []
    for t in range(650, 950, 10):
        lo = interaction(S, "F", t)[4]
        hi = interaction(S, "F", t + 10)[4]
        assert np.all(hi >= lo - 1e-9)
        mix = lo @ x - x @ hi @ x / 2 + radial + block
        r = mix + h - c * t * t - e * t + 2 * f / t
        H = dict(
            L=r[0],
            K=r[1],
            C=r[2],
            KC=min(r[2], 0.75 * r[2] + 0.25 * (r[1] - 10448)),
            LC=22300 + (mix[0] + mix[2]) / 2,
        )
        start = drive(S, p(S, x, t) + q, t)
        for key, lower in H.items():
            if lower > 0:
                values.append(lower)
            else:
                inactive.append(start[key] - lower * (1 / t - 1 / (t + 10)) / R)
    return min(values), max(inactive, default=-np.inf)


def root(x, q):
    def drives(t):
        return drive(S, p(S, x, t) + q, t)

    def func(t):
        return max(drives(t).values())

    lo, hi = 650.0, 950.0
    if func(lo) < 0 or func(hi) > 0:
        lo, hi = 450.0, 1350.0
    T = brentq(func, lo, hi)
    D = drives(T)
    return T, max(D, key=D.get)


def run():
    tests = []
    rows = []
    plots = []
    metrics = []
    planes = []
    for key, ids in [
        ("8a", [14] + GROUP["8a"]),
        ("8b", [14] + GROUP["8b"]),
        ("joint", ALL),
    ]:
        for c in [0.38, 0.45, 0.60]:
            slack, _ = build(ids, c, 10, False)
            tests.append(
                dict(training=key, c=c, lam=0, margin=10, high_only=True, slack=slack)
            )
        slack, Q = build(ids, C, 9.75, True, LAM)
        tests.append(
            dict(training=key, c=C, lam=LAM, margin=9.75, high_only=False, slack=slack)
        )
        assert slack > WIDTH
        X = np.array([DATA[i].x for i in ids])
        for i, x, q in zip(ids, X, Q):
            binary = max(
                C * logsumexp(np.delete(np.log(x) + q / C, j)) for j in range(3)
            )
            assert binary < -WIDTH
            planes.append(
                dict(training=key, id=i, qL=q[0], qK=q[1], qC=q[2], binary_upper=binary)
            )
        for i in ALL:
            x = np.array(DATA[i].x)
            t = DATA[i].t
            q, gap = field(x, X, Q)
            T, phase = root(x, q)
            lower, upper = heat(x, q)
            if i in ids:
                assert gap > WIDTH and abs(T - t) < 9.75 and 650 <= T <= 950
                assert max(abs(q - Q[ids.index(i)])) < 1e-10
            if i == 14:
                res = drive(S, p(S, x, t) + q, t)
                assert max(abs(res[k]) for k in ("K", "L", "LC")) < 1e-10
                phase = "L+K+LC"
            rows.append(
                dict(
                    training=key,
                    id=i,
                    held=i not in ids,
                    observed=t,
                    root=T,
                    phase=phase,
                    error=T - t,
                    transfer_lower=lower,
                    inactive_upper=upper,
                    gap=gap,
                )
            )
        for panel, indices in GROUP.items():
            x0 = np.array(DATA[indices[0]].x)
            x1 = np.array(DATA[indices[-1]].x)
            for u in np.linspace(0, 1, 401):
                x = x0 * (1 - u) + x1 * u
                q, gap = field(x, X, Q)
                T, phase = root(x, q)
                plots.append(
                    dict(
                        training=key,
                        panel=panel,
                        x=x[0 if panel == "8a" else 2],
                        T=T,
                        phase=phase,
                    )
                )
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "lkc_roots.csv", index=False)
    print("lowest transfer", min(df.transfer_lower))
    assert min(df.transfer_lower) > 0 and max(df.inactive_upper) < 0
    for (key, held), a in df.groupby(["training", "held"]):
        metrics.append(
            dict(
                training=key,
                held=held,
                n=len(a),
                rms=np.sqrt(np.mean(a.error**2)),
                peak=a.error.abs().max(),
                passed=sum(a.error.abs() < 10),
                minT=a.root.min(),
                maxT=a.root.max(),
            )
        )
    plots = pd.DataFrame(plots)
    plots.to_csv(OUT / "lkc_curves.csv", index=False)
    print(pd.DataFrame(metrics).round(3))
    for (key, panel), a in plots.groupby(["training", "panel"]):
        dt = np.diff(a["T"])
        print(key, panel, "turns", sum(dt[1:] * dt[:-1] < 0), "step", max(abs(dt)))
    for name, data in [
        ("lkc_planes", planes),
        ("lkc_summary", metrics),
        ("lkc_tests", tests),
    ]:
        pd.DataFrame(data).to_csv(OUT / (name + ".csv"), index=False)


if __name__ == "__main__":
    run()
