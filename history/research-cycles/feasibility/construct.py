"""Realize a feasible set of inequalities with a C2 convex regularization."""

from witness import build, eutectic
from screen import R, S, A, OUT, IDS, DATA, ps, points, thermal, T0
from response import tangent
from scipy.special import logsumexp, rel_entr
from scipy.optimize import brentq
import numpy as np
import pandas as pd

PARENT = ps.controls()["study38"]
ALL = (15, *range(749, 768))
X = np.array([DATA[i].x for i in ALL])
C = 0.5


# Units of g_mix/(RT). Smaller than all required separation slacks.
def width(q):
    return 0.001 if len(q) == 7 else 0.0001


PHASES = (2, 2, 0, 0, 0, 0)


def fields(x, q):
    return x @ q.T - C * rel_entr(x, X[: len(q)]).sum(axis=1)


def smooth(x, q):
    # max over p on simplex of p.f + (2/3)h(1-sum p^1.5)
    if min(x) == 0:
        # The verified separation puts every branch below zero near the boundary.
        return 0.0, np.zeros(3), np.zeros((3, 3))
    f = np.r_[0.0, fields(x, q)]
    vmax = f.max()
    if np.partition(f, -2)[-2] <= vmax - width(q):
        root = vmax - width(q)
    else:
        root = brentq(
            lambda r: np.sum((np.maximum(0, f - r) / width(q)) ** 2) - 1,
            vmax - width(q) * 1.01,
            vmax,
            xtol=1e-16,
        )
    r = np.maximum(0, f - root) / width(q)
    p = r * r
    g = f @ p + (2 / 3) * width(q) * (1 - p @ r)
    b = q - C * np.log(x / X[: len(q)])
    v = p[1:] @ b
    mu = v + g - x @ v
    J = 2 / width(q) * (np.diag(r) - np.outer(r, r) / r.sum())
    Hess = b.T @ J[1:, 1:] @ b - C * p[1:].sum() * np.diag(1 / x)
    return g, mu, Hess


def verify_separation(q):
    rows = []
    for i, (x, a) in enumerate(zip(X[: len(q)], q, strict=True)):
        f = fields(x, q)
        gap = f[i] - max(0.0, np.delete(f, i).max())
        # Gibbs variational identity gives the supremum on each closed binary.
        edge = [C * logsumexp(np.delete(np.log(x) + a / C, j)) for j in range(3)]
        assert gap > width(q) and max(edge) < -width(q)
        g, mu, h = smooth(x, q)
        np.testing.assert_allclose(mu, a, atol=1e-11)
        rows.append(
            dict(
                id=ALL[i],
                gap=gap,
                omit_N=edge[0],
                omit_K=edge[1],
                omit_C=edge[2],
                qN=a[0],
                qK=a[1],
                qC=a[2],
                delta_g_Jmol=g * R * T0,
            )
        )
    return rows


def state(x, t, q):
    return ps.states(S, A, PARENT(S, A, x, t) + R * t * smooth(x, q)[1], t)


def root_at(x, q, m=PARENT):
    mu = smooth(x, q)[1] if q is not None else np.zeros(3)

    def drives(t):
        return ps.states(S, A, m(S, A, x, t) + R * t * mu, t)

    def f(t):
        return max(v[0] for v in drives(t).values())

    # Verify the root lies inside the certified interval.
    t = brentq(f, 840.0, 1050.0)
    z = drives(t)
    k = max(z, key=lambda j: z[j][0])
    return t, k, z[k][1]


def records(q):
    rows = []
    for i, (x, t) in points(ALL[: len(q)]).items():
        pred, k, y = root_at(x, q)
        weak = state(x, t - 10, q)
        hot = state(x, t + 10, q)
        lo = max(d for d, _ in weak.values())
        hi = max(d for d, _ in hot.values())
        assert lo > 0 > hi and abs(t - pred) < 10
        if i == 15:
            assert abs(pred - t) < 1e-6
            p, w = eutectic(t)
            np.testing.assert_allclose(p, PARENT(S, A, x, t) + R * t * q[0], atol=1e-5)
        # For fixed solid, the scaled drive derivative is -transfer enthalpy/(R T²).
        # Check vertex transfer enthalpies including substitution terms.
        H = []
        for a in np.linspace(840, 1050, 106):
            pure = (
                R
                * a
                * a
                * (thermal(PARENT, x, a - 0.01, T0) - thermal(PARENT, x, a + 0.01, T0))
                / 0.02
            )
            H.extend(
                [
                    *pure,
                    0.95 * pure[1] + 0.05 * (pure[0] - 24770),
                    0.75 * pure[2] + 0.25 * (pure[1] - 10448),
                ]
            )
        assert min(H) > 0
        rows.append(
            dict(
                id=i,
                observed=t,
                root=pred,
                error=pred - t,
                phase=k if i != 15 else "N+NK+KC",
                low_Jmol=lo,
                high_Jmol=hi,
                min_sampled_transfer_Jmol=min(H),
                liquid_excess_cp=PARENT.state(S, A, x, pred).cp,
            )
        )
    return rows


def curves(q):
    rows = []
    for name, ratio in [("10a", 0.382), ("10b", 0.6525)]:
        for u in np.linspace(0.17, 0.32, 601):
            x = np.array([u, (1 - u) * ratio / (1 + ratio), (1 - u) / (1 + ratio)])
            t, k, y = root_at(x, q)
            g, mu, h = smooth(x, q)
            B = tangent(x)
            curv = 1 + np.linalg.eigvalsh(
                B.T @ (PARENT.state(S, A, x, T0).h / (R * T0) + h) @ B
            )
            assert curv[0] > 0.15999
            rows.append(
                dict(
                    cut=name,
                    xNa=u,
                    T=t,
                    phase=k,
                    solid_N=y[0],
                    solid_K=y[1],
                    solid_C=y[2],
                    min_eigen=curv[0],
                    max_eigen=curv[1],
                )
            )
    return pd.DataFrame(rows)


def check(q):
    switches = 0
    for u in np.linspace(0.17, 0.32, 301):
        x = np.array([u, (1 - u) * 0.382 / 1.382, (1 - u) / 1.382])
        v = np.array([1.0, -0.3, -0.7])
        g, mu, h = smooth(x, q)
        if v @ h @ v > 1e-6:
            switches += 1
        step = 1e-7
        left, m, _ = smooth(x - v * step, q)
        r, n, _ = smooth(x + v * step, q)
        np.testing.assert_allclose((r - left) / (2 * step), mu @ v, atol=1e-6)
        np.testing.assert_allclose(
            v @ (n - m) / (2 * step), v @ h @ v, rtol=1e-5, atol=2e-5
        )
    assert switches > 0


def run():
    trials = []
    for pair in [(1, 1), (2, 1), (1, 2), (2, 2)]:
        for c in (0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.625, 0.65, 0.66):
            a, b = build(c=c, phases=(*pair, 0, 0, 0, 0))
            trials.append(dict(solid749=pair[0], solid750=pair[1], c=c, slack=b))
    pd.DataFrame(trials).to_csv(OUT / "slack.csv", index=False)
    q, b = build(c=C, phases=PHASES)
    assert b > width(q)
    check(q)
    pd.DataFrame(verify_separation(q)).to_csv(OUT / "planes.csv", index=False)
    pd.DataFrame(records(q)).to_csv(OUT / "roots.csv", index=False)
    qa, ba = build(c=C, phases=(2, 2, *([0] * 17)), ids=ALL)
    assert ba > width(qa)
    check(qa)
    pd.DataFrame(verify_separation(qa)).to_csv(OUT / "planes20.csv", index=False)
    pd.DataFrame(records(qa)).to_csv(OUT / "roots20.csv", index=False)
    transfer = []
    for i, (x, t) in points(ALL).items():
        for label, a in [
            ("study38", None),
            ("SP", None),
            ("certificate7", q),
            ("certificate20", qa),
        ]:
            pred, k, y = root_at(x, a, ps.controls()[label] if a is None else PARENT)
            transfer.append(
                dict(
                    id=i,
                    group="original7" if i in IDS else "other13",
                    model=label,
                    T=t,
                    root=pred,
                    error=pred - t,
                    phase=k,
                )
            )
    pd.DataFrame(transfer).to_csv(OUT / "transfer.csv", index=False)
    curves(qa).to_csv(OUT / "curves20.csv", index=False)
    df = curves(q)
    df.to_csv(OUT / "curves.csv", index=False)
    print(pd.read_csv(OUT / "roots.csv").to_string(index=False))
    for name, d in df.groupby("cut"):
        f = d["T"].values
        mask = np.flatnonzero(np.diff(f)[1:] * np.diff(f)[:-1] < 0) + 1
        print(name, d.max_eigen.max(), d.iloc[mask][["xNa", "T", "phase"]])


if __name__ == "__main__":
    run()
