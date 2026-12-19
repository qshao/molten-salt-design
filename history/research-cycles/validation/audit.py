"""Rebuild the scalar potential and test phase constraints without the old solvers."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.special import xlogy, expit
from scipy.optimize import brentq
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
OLD = HERE.parent / "feasibility" / "results"
sys.path.insert(0, str(OLD.parent))
from screen import DATA, ps, R, costs  # noqa: E402
from surfaces import interaction, matrices, C1, V12  # noqa: E402
from volume36 import params  # noqa: E402
from rubidium36 import fusion  # noqa: E402

MODELS = ps.controls()
N = "NKC"
families = {
    "NKC": [(1, 0, 24770, 0.05), (2, 1, 10448, 0.25)],
    "LKC": [(2, 1, 10448, 0.25)],
    "NR": [(0, 1, 31027, 0.02), (1, 0, 18325, 0.07)],
}


def scalar(s, x, t):
    """Total dimensionless mixing G. Preserve imaginary increments."""
    a = "Cl" if s == "NR" else "F"
    d, k, eta, W, *_ = interaction(s, a, t)
    C = matrices(C1, s, a)
    radial = eta / 2 * (x @ (k * (d - x @ (k * d) / (x @ k)) ** 2))
    g = x @ np.log(x) + (x @ W @ x / 2 + radial + (x * x) @ C @ x) / (R * t)
    if s != "NR":
        J, w = params(V12, s, a)
        assert np.all(J == 1) and len(w) == 1
        g -= np.log1p(w[0] * np.prod(-np.expm1(-12 * x))) / 6
        g += 6 * np.prod(x) * (np.log(6 / 5) if s == N else x[2] - x[1])
    return g


def p(s, x, t, model="study38"):
    if model == "SP":
        return MODELS[model](s, "Cl" if s == "NR" else "F", x, t) / (R * t)
    step = 1j * 1e-22
    return np.array(
        [
            ((1 + step) * scalar(s, (x + step * e) / (1 + step), t)).imag / step.imag
            for e in np.eye(len(x))
        ]
    )


def d(s, t):
    if s == "NR":
        return np.array([costs("N", "Cl", t)[0][0], fusion("Cl", t)]) / (R * t)
    return costs(s, "Cl" if s == "NR" else "F", t)[0] / (R * t)


def solution(host, solute, cap):
    u = min(cap, expit(solute - host))
    return host * (1 - u) + solute * u - xlogy(u, u) - xlogy(1 - u, 1 - u)


def drive(s, mu, t):
    r = mu + d(s, t)
    out = dict(zip(s, r))
    for i, j, H, c in families[s]:
        out[s[j] + s[i]] = solution(r[i], r[j] - H / (R * t), c)
    if s == "LKC":
        out["LC"] = (mu[0] + mu[2]) / 2 - (-22300 + 18.011 * t) / (R * t)
    return out


def invariant(t):
    u = np.exp(-24770 / (R * t))
    k = np.log1p(-u)
    v = np.exp(k - 10448 / (R * t))
    assert u < 0.05 and v < 0.25
    frac = np.linalg.solve([[1, u, 0], [0, 1 - u, v], [0, 0, 1 - v]], DATA[15].x)
    assert min(frac) > 0
    r = np.array([0, k, np.log1p(-v)])
    assert max(abs(drive(N, r - d(N, t), t)[key]) for key in ("N", "NK", "KC")) < 1e-13
    return r - d(N, t), frac


def factors(x, y, w):
    v = y - x
    ell = np.log1p(v / x)
    ratio = np.divide(ell, v, out=1 / x, where=v != 0)
    b = w @ ell

    def kernel(s):
        z = x + s * v
        return 0.5 * (
            np.linalg.norm((w - z) / np.sqrt(z)) * np.linalg.norm(v / np.sqrt(z))
            + (w - z) @ (v / z)
        )

    f, err = quad(kernel, 0, 1, epsabs=2e-13, epsrel=1e-12)
    old = 0.5 * (np.sqrt(max(0, ((w * w) @ ratio - 1) * (v @ ell))) + b)
    assert err < 1e-10 and max(0, b) - 2e-12 <= f <= old + 2e-12
    return b, max(0, f), max(0, old)


def edge():
    rows = []
    x, y = np.array(DATA[15].x), np.array(DATA[751].x)
    U = DATA[751].t - 10
    z = np.array([0, 0.6, 0.4])
    kl = xlogy(z, z / x).sum()
    for r in pd.read_csv(OLD / "edge.csv").itertuples():
        t, model = r.eutectic, r.model
        q, frac = invariant(t)
        qt = p(N, x, U, model) - p(N, x, t, model)
        base = q + qt + d(N, U)
        loss = d(N, t) - qt - d(N, U)
        g = z[1:] @ MODELS[model]("KC", "F", z[1:], U) / (R * U)
        floor = (g - z @ (q + qt)) / kl
        W = list(np.eye(3)) + [np.array([0.05, 0.95, 0]), np.array([0, 0.25, 0.75])]
        F = np.array([factors(x, y, w) for w in W])
        Q = np.array([w @ loss for w in W])
        Q[3:] -= np.array([24770 * 0.05, 10448 * 0.25]) * (1 / t - 1 / U) / R
        prior = min(Q / F[:, 2])
        assert np.allclose(
            [floor, prior, *frac],
            [r.floor_at_most, r.M_above, r.solid_N, r.solid_NK, r.solid_KC],
            atol=2e-8,
            rtol=0,
        )

        def upper(M, band=0):
            # Bound each phase by interpolating its two endpoint gains then maximizing with solid entropy.
            A = base + M * F[:3, 1]
            best = max(A)
            for n, (i, j, H, c) in enumerate(families[N], 3):
                sol = base[j] - H / (R * U) + M * (F[n, 1] - (1 - c) * F[i, 1]) / c
                best = max(best, solution(A[i], sol, c))
            return best + band * (1 / t - 1 / U) / R

        def threshold(B):
            return brentq(lambda M: upper(M, B), 0, 100) if upper(0, B) < 0 else 0.0

        M = threshold(0)
        assert M >= prior - 1e-9
        rows.append(
            dict(
                model=model,
                t=t,
                floor_max=floor,
                original=prior,
                integrated=min(Q / F[:, 1]),
                slack_M=M,
                spread=M / floor,
                M_5kJ=threshold(5000),
                M_10kJ=threshold(10000),
            )
        )
    return pd.DataFrame(rows)


def roots():
    planes = pd.read_csv(OLD / "planes20.csv").set_index("id")
    old = pd.read_csv(OLD / "roots20.csv").set_index("id")
    X = np.array([DATA[i].x for i in planes.index])
    Q = planes[["qN", "qK", "qC"]].values
    rows = []
    for n, i in enumerate(planes.index):
        x, t = X[n], DATA[i].t
        values = Q @ x - 0.5 * ((np.log(x) - np.log(X)) @ x)
        gap = values[n] - max(0, *np.delete(values, n))
        u = x * np.exp(2 * Q[n])
        binary = 0.5 * np.log(max(u.sum() - u))
        assert min(gap, -binary) > 0.0001

        def fun(T):
            return max(drive(N, p(N, x, T) + Q[n], T).values())

        root = brentq(fun, t - 10, t + 10)
        diff = root - old.loc[i, "root"]
        assert abs(diff) < 1e-7
        rows.append(
            dict(
                id=i,
                T=t,
                root=root,
                error=root - t,
                delta_K=diff,
                gap=gap,
                binary_max=binary,
            )
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    for name, df in [("bounds", edge()), ("roots", roots())]:
        df.to_csv(OUT / (name + ".csv"), index=False)
        print(df.to_string(index=False) if name == "bounds" else df.abs().max())
