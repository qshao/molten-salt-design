"""Recover one stable liquid inside the guaranteed decision intervals.
Use only selected readings and previously checked upper and lower forecasts.
"""

from opponents import P, linprog, np, sig, rows_for_grid, brentq, OUT, json
from assay import base, pd


def build(error):
    d = pd.read_csv(OUT / "design_predict24.csv").set_index("target")
    grid = np.unique(np.round(np.r_[np.linspace(0.0, 1.0, 161), [w.x for w in P]], 8))
    rows = []
    rhs = []
    eye = np.eye(len(grid) + 1)
    for u in eye[1:-1]:
        rows.extend([u - eye[-1], -u - eye[-1]])
        rhs.extend([0.0, 0.0])
    k = eye[0].copy()
    for j, h in enumerate(np.diff(grid)):
        k[j + 1] = h
        rows.append(-k.copy())
        rhs.append(5.99)
    for v in P:
        x = v.x
        A = rows_for_grid(grid, x)
        if v.id in base:
            a, b = v.t - 2, v.t + 2
        else:
            mid = d.loc[v.id, "forecast"]
            a, b = mid - error, mid + error
        for sign, t in [(1, b), (-1, a)]:
            g = sig(np.zeros(2), x, t)
            for s in (0, 1):
                if sign < 0 and s != int(x > 0.583):
                    continue
                rows.append(sign * A[s])
                rhs.append(-sign * g[s] - 1.0e-8)
    fit = linprog(
        eye[-1],
        A_ub=rows,
        b_ub=rhs,
        bounds=[(-5.99, None)] + [(None, None)] * (len(grid) - 1) + [(0.0, 23.99999)],
        options={
            "primal_feasibility_tolerance": 1.0e-10,
            "dual_feasibility_tolerance": 1.0e-10,
        },
    )
    if not fit.success:
        return None

    def branch(x):
        p = rows_for_grid(grid, x) @ fit.x
        t = brentq(lambda t: max(sig(p, x, t)), 600.0, 1100.0)
        return t, np.diff(sig(p, x, t))[0]

    xe = brentq(lambda x: branch(x)[1], 0.573, 0.59)
    curve = []
    for x in np.unique(np.r_[xe, np.linspace(0.0001, 0.9999, 1001), [v.x for v in P]]):
        t, g = branch(x)
        k = np.interp(x, grid, np.cumsum(np.r_[fit.x[0], fit.x[1:-1] * np.diff(grid)]))
        curve.append(dict(x=x, t=t, phase="Li" if g > 0 else "K", k=k))
    pd.DataFrame(curve).to_csv(OUT / "decision_curve.csv", index=False)
    return dict(
        knots=grid.tolist(),
        start=fit.x[0],
        slopes=fit.x[1:-1].tolist(),
        L=fit.x[-1],
        xe=xe,
        te=branch(xe)[0],
        error=error,
        forecast={v.id: branch(v.x)[0] for v in P},
    )


def run():
    for e in [0.001, 0.05, 0.10, 0.25, 0.5, 0.75, 1.0, 1.25]:
        z = build(e)
        if z:
            print(e, z["L"], z["xe"], z["te"])
            (OUT / "decision_curve.json").write_text(json.dumps(z))
            return
    raise ValueError("no construction")


if __name__ == "__main__":
    run()
