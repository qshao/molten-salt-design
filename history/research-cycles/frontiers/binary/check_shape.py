"""Verify continuum shape duals via an independent kernel, without the primal programs."""

from shape import OUT, pd, np, qs, contact, records, c, R, jobs, product, solve, Ineq
from scipy.integrate import quad
from bisect import bisect_left


def check(rows, weights):
    if not len(weights):
        return 0.0
    q = np.array(weights, float)
    x = np.array([w.x for w in rows])
    s = np.array([w.s for w in rows])
    sign = np.array([w.sign for w in rows])
    b = np.array([w.b for w in rows])
    assert np.min(q) >= 0
    v = -0.5 * sign * np.where(s, (1 - x) ** 2, x**2)
    gap = v @ q
    if gap:
        ix = np.argmax(-np.sign(gap) * v)
        assert gap * v[ix] < 0
        q[ix] -= gap / v[ix]
    assert abs(v @ q) < 1.0e-12 * np.linalg.norm(q)

    def raw(z):
        t = np.maximum(x, z)
        return (
            -0.5
            * (sign * q)
            @ np.where(s, (1 - t) ** 2, np.maximum(x * x - z * z, 0.0))
        )

    pts = np.unique(np.r_[0.0, x, 1.0])
    # Continuous piecewise quadratic, get interior roots from three sample values.
    val = 0.0
    for a, d in zip(pts, pts[1:]):
        if d - a < 1e-14:
            continue
        t0 = (a + d) / 2
        w0, w1, w2 = raw(t0), raw(a), raw(d)
        rr = np.roots([0.5 * (w1 + w2) - w0, 0.5 * (w2 - w1), w0])
        cut = (
            [a]
            + sorted(
                t0 + 0.5 * (d - a) * v.real
                for v in rr
                if v.imag == 0.0 and abs(v.real) < 1.0
            )
            + [d]
        )
        for lo, hi in zip(cut, cut[1:]):
            val += (hi - lo) * abs((raw(lo) + 4 * raw(0.5 * (lo + hi)) + raw(hi)) / 6)
    return max(0.0, -(q @ b) / val) if val else 0.0


def run():
    f = pd.read_csv(OUT / "smoothness.csv")
    d = pd.read_csv(OUT / "smoothness_dual.csv")
    cases = list(jobs())
    res = []
    for v in f.itertuples(index=False):
        j, subset, kind, tol, anchor, dx, U, xi = cases[v.job]
        assert (v.j, v.part, v.thermal, v.dx, v.anchor) == (j, subset, kind, dx, anchor)
        r = contact(j, U - c.DATA[j].t, xi - c.DATA[j].x[0])
        con, order = qs(r, records(j, subset), kind, tol, anchor, dx)
        if v.status == "order":
            assert order.startswith("order:")
            continue
        s = d[d.job == v.job]
        m = {(w.id, w.sense, w.s, w.sign): w for w in con}
        active = [m[(a.id, a.sense, a.s, a.sign)] for a in s.itertuples()]
        for a, b in zip(active, s.itertuples()):
            assert abs(a.b - b.b) < 1e-12 and abs(a.x - b.x) < 1e-12
        lo = check(active, s.weight)
        err = abs(lo - v.low)
        assert err < 1e-5 * max(lo, 1.0), (v, lo)
        res.append(dict(job=v.job, verified=lo, original=v.low, difference=err))
    g = pd.DataFrame(res)
    g.to_csv(OUT / "smoothness_checked.csv", index=False)
    print(len(g), g.difference.max())


def controls():
    rng = np.random.default_rng(930)
    res = []
    for trial in range(100):
        # Random excess function of fifth degree times the two zeros.
        P = np.polynomial.Polynomial
        f = P(rng.normal(size=6)) * P([0, 1, -1])
        df = f.deriv()
        q = f.deriv(3)
        pts = [0.0, 1.0] + [
            r.real for r in q.deriv().roots() if r.imag == 0.0 and 0 < r.real < 1.0
        ]
        L = np.max(abs(q(np.array(pts))))
        rows = []
        for x in rng.uniform(0.015, 0.985, 6):
            for s, sign in product([0, 1], [1, -1]):
                rows.append(
                    Ineq(
                        str(x),
                        "test",
                        x,
                        s,
                        sign,
                        sign * (f(x) + (s - x) * df(x)) + rng.uniform(0.001, 0.003),
                    )
                )
        ans, z = solve(rows, 19, True)
        assert z is not None
        low = check(rows, z[2])
        assert low <= L + 1e-6
        res.append(dict(trial=trial, true_L=L, bound=low, slack=L - low))
    pd.DataFrame(res).to_csv(OUT / "smoothness_synthetic.csv", index=False)


if __name__ == "__main__":
    run()
    controls()
