"""Two comparisons with one known terminal at one temperature. No binary invariant used."""

from sensitivity import c, np, pd, R, OUT, fusion
from band import limits, contact
from itertools import product
from pathlib import Path
from scipy.optimize import brentq
from functools import lru_cache


def drive(y, t):
    return c.ps.drives("NC", "F", np.zeros(2), t)["N"] / (R * t) + np.log(y)


def first(hot, cold, y, x, B, A, H):
    assert 0 < x < y < 1 and B > A
    d = drive(1.0, B)
    inv = 1 / A - 1 / B
    h_min = H * inv / R
    p = 2 * (d + np.log(y)) / (1 - y) ** 2
    q = 2 * (d + np.log(x) + h_min) / (1 - x) ** 2
    L = (q - p) * 1.5 / (y - x)
    # Invert the required bound at each L threshold.
    slope = 3 * inv / (R * (1 - x) ** 2 * (y - x))
    1 + 2 * np.log(y) / (1 - y) + 2 * d / (1 - y)
    m = d / (-np.log(y))
    # nonnegative pure-solvent projection gives the separate lower bound on n.
    return dict(
        hot=hot,
        cold=cold,
        y=y,
        x=x,
        B=B,
        A=A,
        H=H,
        p=p,
        q=q,
        L=L,
        G_max=m,
        H4=H + (4 - L) / slope,
        H12=H + (12 - L) / slope,
        H24=H + (24 - L) / slope,
    )


def bounds(i, px, axis, err, xerr, tol):
    q = c.DATA[i]
    if i < 74:
        n = 1865.0
        m = 1302.0
        dt = 500.0
    else:
        assert False
    dx = (px + axis) / n + xerr
    dT = (px + axis) * dt / m + tol + err
    return q.x[0] - dx, q.x[0] + dx, q.t - dT, q.t + dT


def point(i, j, p, a, assay, dt, h):
    y0, y, lo, hi = bounds(i, p, a, dt, assay, 10.0)
    x, x1, t, up = bounds(j, p, a, dt, assay, 10.0)
    if up >= lo or x1 >= y0:
        return None
    v = first(i, j, y, x, lo, up, h)
    _, M, S = limits(contact(4, lo - c.DATA[4].t))
    transfer = []
    for k, m in c.ps.controls().items():

        def f(T):
            v = np.array([x, 1 - x])
            D = c.ps.drives("NC", "F", m("NC", "F", v, T), T)["N"] / (R * T)
            return D

        H = (f(up) - f(lo)) * R / (1 / up - 1 / lo)
        transfer.extend([(k + "_H", H), (k + "_L", first(i, j, y, x, lo, up, H)["L"])])
    return dict(px=p, axis=a, dx=assay, dt=dt, study38=M, SP=S, **v, **dict(transfer))


def run():
    rows = []
    for (i, j), (p, a), u, v, h in product(
        [(52, 54), (64, 65)],
        [(0, 0), (2, 2), (4, 2), (6, 2)],
        [0, 0.001, 0.005, 0.01],
        [0, 2, 5, 10],
        [0, 10000, 15000, 20000, 25000, 30000],
    ):
        z = point(i, j, p, a, u, v, h)
        if z is not None:
            rows.append(z)
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "terminal.csv", index=False)
    print(
        f[(f.dt == 0) & (f.H == 20000) & (f.dx.isin([0, 0.005, 0.01]))]
        .drop(columns=["axis", "dt", "H"])
        .round(2)
        .to_string(index=False)
    )
    rng = np.random.default_rng(23062)
    # Compare affine k with bounds from the two weighted-integral averages.
    from scipy.integrate import quad

    errors = []
    for _ in range(300):
        x, y = sorted(rng.uniform(0.05, 0.98, 2))
        a, b = rng.normal(size=2)
        m = lambda x: (
            2 * quad(lambda z: (1 - z) * (a + b * z), x, 1.0)[0] / (1 - x) ** 2
        )
        errors.append(abs(1.5 * (m(y) - m(x)) / (y - x) - b))
    assert max(errors) < 1e-9
    print("max integration error", max(errors))


if __name__ == "__main__":
    run()
