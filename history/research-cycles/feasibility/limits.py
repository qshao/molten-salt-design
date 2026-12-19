"""Solid-specific analytic inequalities, thermal stresses and shape checks."""

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from screen import (
    S,
    A,
    R,
    ps,
    points,
    E,
    IDS,
    OUT,
    T0,
    DATA,
    Screen,
    NAMES,
    costs,
    reference,
)
from response import contrast
from witness import eutectic
from surfaces import interaction, matrices, C1
from itertools import product


def thermal_bounds():
    # Each scaled pure drive has derivative -H/T^2. Pure H increases here.
    _, h, b, c, e, f = costs.__globals__["standard"](S, A)
    assert min(-2 * c * 1050 - e) > 0 and max(f) <= 0
    pure = h - c * 840**2 - e * 840 + 2 * f / 840
    low, high = [interaction(S, A, t)[4] for t in (840, 1050)]
    assert np.all(low <= high) and np.all(np.diag(low) == 0)
    # For ternary x, sum_{i<j} x_i x_j <= 1/3. Radial partial H >= 0.
    C = matrices(C1, S, A)
    assert C.min() >= 0
    bound = pure + low.min(axis=1) - high.max() / 3 - 2 * C.max()
    vertices = [
        *bound,
        0.95 * bound[1] + 0.05 * (bound[0] - 24770),
        0.75 * bound[2] + 0.25 * (bound[1] - 10448),
    ]
    assert min(vertices) > 4000
    pd.DataFrame(
        dict(phase=["N", "K", "C", "NKcap", "KCcap"], lower_Jmol=vertices)
    ).to_csv(OUT / "thermal.csv", index=False)


def demands(model, x, t, y, u, band=0, floor=0):
    m = ps.controls()[model]
    rows = contrast(model, m, 15, 751, x, y, t, u)
    vertices = [E[0], E[1], E[2], 0.05 * E[0] + 0.95 * E[1], 0.25 * E[1] + 0.75 * E[2]]
    out = []
    for w, row in zip(vertices, rows):
        q = (row["Q"] - band * (1 / t - 1 / u)) / R
        rhs = q - floor * (w @ np.log(y / x))
        F = row["F"]
        out.append(
            max(floor, floor + rhs / F) if F > 1e-13 else (np.inf if rhs > 0 else floor)
        )
    return [out[0], min(out[1], out[3]), min(out[2], out[4])]


def bounds():
    rows = []
    for model, band, floor, j in product(
        ps.controls(), (0, 5000, 10000), (0, 0.2, 0.5), (750, 751)
    ):
        y, u = points()[j]
        a = {
            i: demands(model, x, t + 10, y, u - 10, band, floor)
            for i, (x, t) in points().items()
            if t + 20 < u
        }
        for k, p in enumerate(NAMES):
            i = max(a, key=lambda i: a[i][k])
            rows.append(
                dict(
                    model=model,
                    band=band,
                    floor=floor,
                    target=j,
                    phase=p,
                    limiting_feed=i,
                    M_above=a[i][k],
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "phase_bounds.csv", index=False)
    edge = []
    for model, m in ps.controls().items():
        for t in (841.2, 851.2, 861.2):
            x = points()[15][0]
            p, y = eutectic(t)
            mu = p / (R * t) + reference(m, x, T0) - reference(m, x, t)

            def bound(z):
                a = np.array([z, 1 - z])
                return (
                    a
                    @ (m("KC", A, a, T0) / (R * T0) - mu[1:])
                    / (a @ np.log(a / x[1:]))
                )

            u = minimize_scalar(bound, bounds=(0.001, 0.999), method="bounded")
            M = min(demands(model, x, t, points()[751][0], T0))
            edge.append(
                dict(
                    model=model,
                    eutectic=t,
                    solid_N=y[0],
                    solid_NK=y[1],
                    solid_KC=y[2],
                    floor_at_most=bound(0.6),
                    xK_min=u.x,
                    refined=u.fun,
                    M_above=M,
                    spread_above=M / bound(0.6),
                )
            )
    pd.DataFrame(edge).to_csv(OUT / "edge.csv", index=False)


def shape():
    # At xNa=.24, quantify the ceiling needed to avoid the high-to-low reversal.
    x, t = points()[15]
    rows = []
    for model, band, shift, ratio in product(
        ps.controls(), (0, 5000, 10000), (0, 0.005), (0.3815, 0.382, 0.3825)
    ):
        y = np.array([0.24, 0.76 * ratio / (1 + ratio), 0.76 / (1 + ratio)])
        for dx in (
            [np.zeros(3)]
            if not shift
            else [np.roll([shift, -shift, 0], n) * s for n in range(3) for s in (1, -1)]
        ):
            for px in (0, 2, 4):
                u = DATA[750].t - 10 - px * 500 / 408
                a = demands(model, x + dx, t + 10, y, u, band)
                rows.append(
                    dict(
                        model=model,
                        band=band,
                        assay=shift,
                        ratio=ratio,
                        dxN=dx[0],
                        dxK=dx[1],
                        pixels=px,
                        M_to_avoid_drop=min(a),
                        forced_rise_K=DATA[750].t
                        - DATA[749].t
                        - 20
                        - 2 * px * 500 / 408,
                    )
                )
    pd.DataFrame(rows).to_csv(OUT / "shape.csv", index=False)


def finite():
    # A necessary relaxation, imposing only the 751 lower edge and every upper edge.
    # Continuous solid solutions at 751 covered by their tangent upper bounds.
    rows = []
    for model, floor, band, ids in product(
        ps.controls(), (0, 0.2), (0, 5000), (IDS, IDS[1:])
    ):
        s = Screen(
            points(ids),
            model=model,
            floor=floor,
            band=band,
            parts=8,
            edges=20,
            upper_only=True,
        )
        for k in range(3):
            trials = []
            for j in range(8 if k else 1):
                cap = [0, 0.05, 0.25][k]
                for row in s.lower(751, k, j * cap / 8, (j + 1) * cap / 8):
                    r = s.solve([row])
                    if r is not None:
                        # Check dual support and residual in original unscaled constraints.
                        a, b, _ = zip(*(s.rows + [row]))
                        d = r.ineqlin.marginals
                        assert max(d) < 1e-10 and abs(d @ b - r.fun) < 1e-6
                        assert max(abs(d @ np.array(a) - s.M)) < 1e-6
                        trials.append(r.fun)
            rows.append(
                dict(
                    model=model,
                    band=band,
                    floor=floor,
                    n=len(ids),
                    phase=NAMES[k],
                    feasible_relaxations=len(trials),
                    M_LP=min(trials) if trials else np.nan,
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "finite.csv", index=False)


if __name__ == "__main__":
    thermal_bounds()
    bounds()
    shape()
    finite()
