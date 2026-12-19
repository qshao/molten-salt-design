"""Repeat the previous binary problems and check continuous reconstruction."""

from moments import OUT, pd, np, consistent, contact, arcs, check_arcs, evaluate, Liquid
from shape import jobs, qs, records, c, dual, Pool
from check_shape import check


def reconstruct(o, vec):
    L = max(0.0, evaluate(o.L, vec))
    k = o.k[0].val(vec)
    t0 = o.pa[0].val(vec)
    t1 = o.pb[0].val(vec)
    err = []
    for i, (x, h) in enumerate(zip(o.p, np.diff(o.p))):
        z = np.array([q.val(vec) for q in o.mom[i]])
        knots = arcs(*z, L)
        for a, b, w in knots:
            # Integrate the affine curvature on the original coordinates.
            x0 = x + h * a
            dx = h * (b - a)
            v = 2 * w - L
            slope = k * dx + v * dx * dx / 2
            moment = x0 * slope + k * dx * dx / 2 + v * dx**3 / 3
            t0 += slope - moment
            t1 -= moment
            k += v * dx
        err.extend(
            [
                abs(t0 - o.pa[i + 1].val(vec)),
                abs(t1 - o.pb[i + 1].val(vec)),
                abs(k - o.k[i + 1].val(vec)),
            ]
        )
    return max(err)


def rerun(job):
    v, e = job
    j, subset, kind, tol, anchor, dx, U, xi = e
    r = contact(j, U - c.DATA[j].t, xi - c.DATA[j].x[0])
    con, order = qs(r, records(j, subset), kind, tol, anchor, dx)
    o, z = consistent(con, tol=1e-10)
    p = max(0.0, z.obj)
    q = o.multipliers[1:]
    # Remove negligible terms before correcting the unrestricted constant.
    q[q < 1.0e-10 * max(q)] = 0.0
    if p < 1e-6:
        q *= 0.0
    d = check(con, q) if any(q) else 0.0
    residual = o.check(z.x)
    err = reconstruct(o, z.x)
    return dict(
        job=v["job"],
        system=v["system"],
        part=subset,
        L=p,
        status=z.status,
        dual=d,
        rec=err,
        residual=residual,
        lower=v["low"],
        upper=v["high"],
        better=p - v["low"],
        gap=p - d,
        above=p - v["high"],
        oldgap=v["high"] - v["low"],
    )


def run():
    F = pd.read_csv(OUT.parent / "binary" / "smoothness.csv")
    J = list(jobs())
    work = [(v, J[v["job"]]) for v in F.to_dict("records") if v["status"] == "ok"]
    with Pool(4) as P:
        A = pd.DataFrame(P.map(rerun, work))
    A.to_csv(OUT / "replicated.csv", index=False)
    print(len(A), A.status.value_counts())
    print(
        A[["L", "better", "gap", "rec", "residual", "above", "oldgap"]].agg(
            ["min", "max"]
        )
    )
    print(A.nlargest(6, "oldgap").round(7).to_string(index=False))
    print(A.iloc[(A.gap.abs() / (1 + A.L)).nlargest(5).index].to_string(index=False))


if __name__ == "__main__":
    run()
