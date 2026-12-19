"""Sharp phase support for two feeds without fixed boundary data."""

from itertools import permutations
import numpy as np
import pandas as pd
from scipy.optimize import minimize, brentq
from scipy.special import xlogy
from base import DATA, OUT, R, X, base, d, factors, groups, vertices


def support(x, y, w):
    x = np.asarray(x)
    y = np.asarray(y)
    w = np.asarray(w)
    if np.array_equal(x, y):
        return 0.0, np.zeros_like(x)
    v = x * y
    if np.min(w) > 0 and np.sum(v / w) <= 1:
        delta = np.log(w / x)
        return w @ delta, delta

    # Divide the concave sqrt sum minus one by (1-u²) via rationalization.
    def loss(u):
        return np.sum((v - w * w) / (np.sqrt((1 - u * u) * v + (u * w) ** 2) + w))

    u = brentq(loss, 0, np.nextafter(1.0, 0.0), xtol=2e-15, rtol=1e-15)
    z = (u * w + np.sqrt((u * w) ** 2 + (1 - u * u) * v)) / (1 + u)
    delta = np.log(z / x)
    assert max(x @ np.exp(delta), y @ np.exp(-delta)) < 1 + 1e-9
    return w @ delta, delta


def pure(x, y, k):
    r = np.sqrt(x * y)
    rho = r.sum()
    # Stable arcosh(1+t) representation.
    t = 0.5 * np.sum((np.sqrt(x) - np.sqrt(y)) ** 2)
    h = max(0, t * (1 + rho - 2 * r[k]) / (2 * r[k]))
    return max(0, 0.5 * np.log(y[k] / x[k]) + 2 * np.arcsinh(np.sqrt(h / 2)))


def verify(n=120):
    rng = np.random.default_rng(72539)
    err = []
    for i in range(n):
        size = 2 + i % 4
        x, y, w = rng.dirichlet(np.ones(size) * 2, 3)
        for k in range(size):
            v, _ = support(x, y, np.eye(size)[k])
            assert abs(v - pure(x, y, k)) < 2e-11
        if i % 3 == 1:
            w[0] = 0
            w /= w.sum()
        if i % 3 == 2:
            w = (x + y) / 2
        val, delta = support(x, y, w)
        b, f, f0 = factors(x, y, w)
        assert val >= max(0.0, b) - 1e-11 and val <= f + 1e-11
        # Independent numerical optimization.
        con = [
            dict(
                type="ineq",
                fun=lambda z: 1 - x @ np.exp(z),
                jac=lambda z: -x * np.exp(z),
            ),
            dict(
                type="ineq",
                fun=lambda z: 1 - y @ np.exp(-z),
                jac=lambda z: y * np.exp(-z),
            ),
        ]
        r = minimize(
            lambda z: -w @ z,
            0.5 * np.log(y / x),
            jac=lambda z: -w,
            constraints=con,
            method="SLSQP",
            options={"ftol": 1e-12, "maxiter": 200},
        )
        err.append(abs(r.fun + val))
    assert max(err) < 1e-7
    return max(err)


def table():
    rows = []
    for key in ["sodium", "lithium", "chloride"]:
        for i, j in permutations(groups[key], 2):
            s = DATA[i].s
            lo = DATA[i].t + (0 if i in (14, 15) else 10)
            hi = DATA[j].t - 10
            if hi <= lo:
                continue
            x, y = X(i), X(j)
            theta = 1 / lo - 1 / hi
            h = base(i, lo) - base(i, hi)
            for k, w, H in vertices(s):
                gain, delta = support(x, y, w)
                ell, f, old = factors(x, y, w)
                Q = (
                    w @ (h + d(s, lo) - d(s, hi)) - H * theta / R
                    if k != "LC"
                    else w @ h + 22300 * theta / R
                )
                assert gain <= f + 1e-10 and gain >= max(0, ell) - 1e-10
                if len(k) == 1:
                    assert abs(pure(x, y, s.index(k)) - gain) < 1e-9

                def ratio(v):
                    return 0 if Q <= 0 else Q / v if v > 1e-13 else np.inf

                rows.append(
                    dict(
                        group=key,
                        i=i,
                        j=j,
                        phase=k,
                        lo=lo,
                        hi=hi,
                        Q=Q,
                        ideal=ell,
                        norm=old,
                        integral=f,
                        sharp=gain,
                        old_M=ratio(f),
                        new_M=ratio(gain),
                        gain_reduction=f - gain,
                        normalized_witness="/".join(f"{z:.12g}" for z in delta),
                    )
                )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    print("Numerical support discrepancy", verify())
    df = table()
    df.to_csv(OUT / "support.csv", index=False)
    print(len(df), "endpoints")
    print(df.nlargest(5, "gain_reduction").iloc[:, :-1].round(5))
    w = df.groupby(["group", "i", "j"])[["old_M", "new_M"]].min().reset_index()
    print(w.groupby("group")[["old_M", "new_M"]].max())
    print(w.assign(difference=w.new_M - w.old_M).nlargest(6, "difference"))
