"""Sufficient example with a competing regular crystal at all compositions."""

from regular import (
    solve,
    terms,
    psi,
    best,
    cap,
    check,
    P,
    r,
    np,
    pd,
    OUT,
    R,
    drive,
    brentq,
    splits,
)
from local import parent, fusion
from shape import polynomials, linprog, Ineq
import json


def sig(h, x, t):
    return np.array([drive(r, s, x, t, "cal") for s in (0, 1)]) + h


def rows_for_grid(gr, x):
    """Express the two correction partials and curvature in terms of k(0), v."""
    a = gr[:-1]
    w = np.diff(gr)
    lo = np.minimum(x, gr[1:]) - a
    d = np.maximum(0.0, lo)
    # Contribution to K partial from v on [a,a+d] equals -int (x²-y²)/2 dy.
    K = -0.5 * d * (x * x - a * a - a * d - d * d / 3)
    # Li partial at x is -1/2 int (1-max(x,y))² v(y)dy.
    Li = -0.5 * (
        d * (1 - x) ** 2
        + (w - d) * ((1 - a - d) ** 2 - (1 - a - d) * (w - d) + (w - d) ** 2 / 3)
    )
    return np.array([np.r_[-x * x / 2, K, 0.0], np.r_[-((1 - x) ** 2) / 2, Li, 0.0]])


def program(grid, W, split, lo, hi, tol):
    mats = []
    rhs = []

    def add(row, b):
        mats.append(row)
        rhs.append(b)

    ident = np.eye(len(grid) + 1)
    for unit in ident[1:-1]:
        add(unit - ident[-1], 0.0)
        add(-unit - ident[-1], 0.0)
    k = ident[0].copy()
    add(-k, 4.0)
    for j, w in enumerate(np.diff(grid)):
        k[j + 1] += w
        add(-k.copy(), 4.0)
    for v, s in split:
        x = v.x
        A = rows_for_grid(grid, x)
        for direction, t, candidates in [
            (1, v.t + tol, hi[v.id]),
            (-1, v.t - tol, [lo[v.id]]),
        ]:
            p = sig(np.zeros(2), x, t)
            for y in candidates:
                z = np.array([1 - y, y])
                add(direction * z @ A, direction * (psi(y, t, W) - z @ p) - 1.0e-7)
    result = linprog(
        ident[-1],
        A_ub=mats,
        b_ub=rhs,
        bounds=(None, None),
        method="highs",
        options={
            "primal_feasibility_tolerance": 1.0e-9,
            "dual_feasibility_tolerance": 1.0e-9,
        },
    )
    assert result.success
    return result.x


def go(W):
    split = list(splits(P, 2))[1]
    z, o, state = solve(split, W, 2, niter=3)
    a, vals = check(z.x, state, W, 2.0)
    lo = {i: b if s == 0 else 1 - b for i, s, b, y, _, _ in vals}
    hi = {i: [0.0, 1.0, y if s == 0 else 1 - y] for i, s, b, y, _, _ in vals}
    grid = np.unique(np.r_[np.linspace(0.0, 1.0, 81), [v.x for v in P]])
    for _ in range(8):
        vec = program(grid, W, split, lo, hi, 2.0)
        err = -1.0e9
        for v, s in split:
            for sg in [1, -1]:
                t = v.t + sg * 2.0
                K, Li = sig(rows_for_grid(grid, v.x) @ vec, v.x, t)
                d, y = best(Li - K, t, W)
                if sg > 0:
                    hi[v.id].append(y)
                else:
                    lo[v.id] = y
                err = max(err, sg * (K + d))
        if err < -1.0e-8:
            break
    assert err < 0 and vec[-1] < 24
    k = np.cumsum(np.r_[vec[0], np.diff(grid) * vec[1:-1]])
    assert k.min() > -4.000000001

    def maxD(x, t):
        K, L = sig(rows_for_grid(grid, x) @ vec, x, t)
        d, y = best(L - K, t, W)
        return K + d, y, L - K

    def branch(x):
        T = brentq(lambda t: maxD(x, t)[0], 600.0, 1100.0)
        return T, *maxD(x, T)[1:]

    xE = brentq(lambda x: branch(x)[2], 0.58, 0.586)
    TE = branch(xE)[0]
    print(W, "L", vec[-1], "k", k.min(), "err", err, "eutectic", xE, TE)
    curves = []
    for x in np.unique(np.r_[xE, np.linspace(0.001, 0.999, 999), [v.x for v in P]]):
        T, y, d = branch(x)
        p = np.array([fusion(l, "Cl", T) for l in "LK"]) + parent(r, "cal", x, T).mu(x)
        H = y * p[0] + (1 - y) * p[1] - W * y * (1 - y)
        c = 1 + x * (1 - x) * (
            np.interp(x, grid, k) + parent(r, "cal", x, T).hess / (R * T)
        )
        assert H > 0 and c > 0 and (xE - x) * (x - y) >= -1e-8
        curves.append(dict(W=W, x=x, T=T, y=y, gap=d, H=H, factor=c))
    out = []
    for v, s in split:
        T, y, d = branch(v.x)
        assert abs(T - v.t) < 2 and int(d > 0) == s
        out.append(
            dict(W=W, id=v.id, x=v.x, T=T, error=T - v.t, y=y, phase="LK"[1 - s])
        )
    return (
        dict(
            W=W,
            L=vec[-1],
            start=k[0],
            slopes=vec[1:-1].tolist(),
            knots=grid.tolist(),
            xE=xE,
            TE=TE,
            margin=-err,
        ),
        curves,
        out,
    )


def run():
    results = []
    curves = []
    rr = []
    for W in (24700, 100000):
        z, a, b = go(W)
        results.append(z)
        curves.extend(a)
        rr.extend(b)
    (OUT / "regular_positive.json").write_text(json.dumps(results, indent=1))
    pd.DataFrame(curves).to_csv(OUT / "regular_curves.csv", index=False)
    pd.DataFrame(rr).to_csv(OUT / "regular_accepted.csv", index=False)


if __name__ == "__main__":
    run()
