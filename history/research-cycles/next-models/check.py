"""Necessary conditions for a scaled cycle 6 entropy motif. No liquid fitting."""

from pathlib import Path
import sys
import csv
import numpy as np
from scipy.optimize import brentq

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "cycle6"))
from tree import BASE, DATA, R, ps, save, atom

with (here.parents[1] / "research-plan/records.csv").open() as source:
    ledger = list(csv.DictReader(source))
err = np.array([float(r["study38_error_K"]) for r in ledger])
n = np.array([len(r["cations"]) for r in ledger])
assert len(err) == 391
save(
    here / "budget.csv",
    [
        dict(
            cations=i,
            rows=sum(n == i),
            above40=sum(abs(err[n == i]) > 40),
            sse_share=sum(err[n == i] ** 2) / sum(err**2),
            rms_if_other_rows_perfect_K=np.sqrt(sum(err[n == i] ** 2) / len(err)),
        )
        for i in (2, 3, 4)
    ],
)

q = DATA[524]
s, a = q.s, q.a
x = np.array(q.x)
assert s == "NKR" and a == "F" and np.allclose(x, [0.21, 0.05, 0.74])
m = np.array([1, 1, 4])
v = np.array([1.0, 1.0, -2.0])


def P(z):
    return 30 * np.prod(z**m)


def delta_mu(z, c):
    b = c * P(z) / (1 + c * P(z))
    return -np.log1p(c * P(z)) - b * (m / z - 6)


rows = []
for T in [q.t + 10, q.t + 20]:
    rt = R * T
    mu = BASE(s, a, x, T)
    assert np.allclose(delta_mu(x, 1) * rt, atom(x, "shell", s, a, T).mu(x))
    D = ps.states(s, a, mu, T)["R"][0]
    # Monotone decreasing for c>=0, because 1+4/.74-6>0.
    assert 1 + m[-1] / x[-1] - sum(m) > 0
    c_min = brentq(lambda c: D + rt * delta_mu(x, c)[2], 0.0, 10.0)
    for e in [0.025, 0.01, 0.005, 0.002, 0.001, 0.0005, 0.0001]:
        z = np.array([e, e, 1 - 2 * e])
        h0 = v @ (BASE.state(s, a, z, T).h / rt + np.diag(1 / z)) @ v
        u = (v @ (m / z)) ** 2
        w = (v * v) @ (m / z**2)
        b = np.sort(np.roots([u, w - u, h0]))
        assert np.isreal(b).all() and 0 < b[0] < b[1] < 1
        lo, hi = b / (1 - b) / P(z)
        # Independent curvature check via directional chemical potential differences.
        c = c_min

        def gradient(t):
            y = z + t * v
            return v @ (BASE(s, a, y, T) / rt + delta_mu(y, c))

        step = e * 1e-5
        numeric = (gradient(step) - gradient(-step)) / (2 * step)
        b0 = c * P(z) / (1 + c * P(z))
        h = h0 + b0 * (w - u) + b0 * b0 * u
        assert abs(numeric - h) < 1e-7 * max(h0, 1)
        rows.append(
            dict(
                T_K=T,
                D_Rb_Jmol=D,
                min_weight_from_Rb=c_min,
                xNa=x[0],
                xK=x[1],
                xRb=x[2],
                test_Na_K_each=e,
                unstable_from=lo,
                unstable_to=hi,
                curvature_at_min=h,
                numerical_curvature=numeric,
            )
        )
    r = [z for z in rows if z["T_K"] == T]
    assert r[0]["unstable_from"] < c_min < r[0]["unstable_to"]
    assert all(p["unstable_to"] > j["unstable_from"] for p, j in zip(r, r[1:]))
    print(T, c_min, r[0]["unstable_from"], r[-1]["unstable_to"])
save(here / "shell.csv", rows)
