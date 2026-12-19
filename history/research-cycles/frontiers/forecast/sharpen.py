"""Turn cone knots into a feasible piecewise-constant third derivative and a fresh dual."""

from moments import OUT, pd, np, arcs, evaluate
from shape import polynomials, linprog, dual, Pool, qs, contact, c, records, jobs
from verify_moments import consistent, check


def knots(o, z):
    L = max(0.0, evaluate(o.L, z.x))
    points = []
    for x, h, ts in zip(o.p, np.diff(o.p), o.mom):
        seq = arcs(*(v.val(z.x) for v in ts), L)
        for a, b, y in seq:
            points.append(x + h * a)
    return list(o.p) + points


def initial(rows, points):
    z, x, Q = polynomials(rows, 1)
    knots = np.unique(np.r_[x, points])
    a = knots[:-1]
    b = knots[1:]
    t = (a + b) / 2
    h = b - a
    i = np.minimum(np.searchsorted(x, t, side="right") - 1, len(x) - 2)
    w = x[i + 1] - x[i]
    m = 2 * (t - x[i]) / w - 1.0
    F = (Q[:, 0, i] + Q[:, 1, i] * m + Q[:, 2, i] * (m**2 + (h / w) ** 2 / 3)) * h
    return z, x, Q, knots, F


def certificate(rows, points):
    z, x, Q, t, F = initial(rows, points)
    n = len(t) - 1
    # split the free derivative u on every interval as -L+u', 0<=u'<=2L.
    D = np.column_stack([z, F, -F.sum(axis=1)])
    V = np.column_stack([np.zeros(n), np.eye(n), -2 * np.ones(n)])
    B = np.vstack([D, V])
    g = np.r_[[v.b for v in rows], np.zeros(n)]
    scale = np.r_[np.minimum(1.0e4, 1.0 / np.maximum(abs(z), 0.0001)), np.ones(n)]
    arg = np.r_[np.zeros(n + 1), 1.0]
    opt = dict(
        primal_feasibility_tolerance=1e-9,
        dual_feasibility_tolerance=1e-9,
        small_matrix_value=1e-12,
    )
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = linprog(
            arg,
            A_ub=B * scale[:, None],
            b_ub=g * scale,
            bounds=[(None, None)] + [(0, None)] * (n + 1),
            method="highs",
            options=opt,
        )
    if not r.success:
        return None
    hi = r.fun
    q = -r.ineqlin.marginals[: len(z)] * scale[: len(z)]
    lo, area, norm, q = dual(rows, q)
    assert abs((check(rows, q) if any(q) else 0) - lo) < max(1, lo) * 3e-6
    r.x[1:-1] = np.clip(r.x[1:-1], 0.0, 2 * hi)
    residual = max(B @ r.x - g)
    s = np.einsum("i,ijk->jk", q, Q)
    extra = []
    for a, b, (u, v, w) in zip(x, x[1:], s.T):
        if max(abs(u), abs(v), abs(w)) < 1.0e-11:
            continue
        for root in np.roots((w, v, u)):
            if root.imag == 0 and -1 < root.real < 1:
                extra.append(a + (b - a) * 0.5 * (root.real + 1))
    return dict(lo=lo, hi=hi, gap=hi - lo, res=residual, n=n), extra, r.x, t, q


def improve(rows, points):
    out = None
    for k in range(12):
        ans = certificate(rows, points)
        if not ans:
            break
        A, extra, *_ = ans
        if out is None or A["gap"] < out[0]["gap"]:
            out = ans
        if A["gap"] < 1.0e-7 * max(1.0, A["hi"]) or not extra:
            break
        points = points + extra
    return out, k + 1


def trial(job):
    v, e = job
    j, subset, kind, tol, anchor, dx, U, xi = e
    r = contact(j, U - c.DATA[j].t, xi - c.DATA[j].x[0])
    con, order = qs(r, records(j, subset), kind, tol, anchor, dx)
    o, z = consistent(con, tol=1e-10)
    p = knots(o, z)
    ans, steps = improve(con, p)
    if ans is None:
        ans, steps = improve(con, list(o.p))
    if ans is None:
        return dict(job=v["job"], status="fail")
    A, _, vec, t, q = ans
    return dict(
        job=v["job"], status="ok", steps=steps, soc=z.obj, error=z.obj - A["lo"], **A
    )


def run():
    F = pd.read_csv(OUT.parent / "binary" / "smoothness.csv")
    J = list(jobs())
    work = [(v, J[v["job"]]) for v in F.to_dict("records") if v["status"] == "ok"]
    with Pool(4) as P:
        A = pd.DataFrame(P.map(trial, work))
    A.to_csv(OUT / "refined.csv", index=False)
    print(A.status.value_counts())
    print(A.nlargest(6, "gap").to_string(index=False))
    print(A.res.max())


if __name__ == "__main__":
    run()
