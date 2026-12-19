"""Universal activity and upper-melting bounds from stability and smoothness."""

from local import c, R, brentq, np, pd, OUT, lru_cache
from edge_contact import drive
from compatible import sets
from math import log, log1p
from scipy.integrate import quad


@lru_cache(None)
def root(L):
    if L == 0:
        return 0.5
    return brentq(lambda t: 1 / t**2 - 1 / (1 - t) ** 2 - L, 1.0e-10, 0.5, xtol=1.0e-15)


def near(z, a, L):
    return -log1p(-z) - z * z * (0.5 / (a * (1 - a)) + L * (a / 2 - z / 3))


def lower(z, L):
    """Smallest -ln activity at 1-z with ideal singularity. z<1."""
    a = root(L)
    if z <= a:
        return near(z, a, L)
    d = near(a, a, L)
    if z <= 1 - a:
        return d
    b = 1.0 - a
    # Integral over [1-a,z] of t I(t)-t*(I(a)+L*(t-b)).
    return (
        d
        + log(a / (1 - z))
        - 0.5 * (z - b) * (z + b) / (a * b)
        - L * (z - b) ** 2 * (b / 2 + (z - b) / 3)
    )


def partial(solute, L, cost):
    if cost == 0:
        return 0.0
    return cost * (lower(solute, L / cost) + log1p(-solute))


def bounds(x, L, m, M):
    assert 0 <= m <= 1 <= M
    a = np.log(x)
    u = a - np.array([partial(1.0 - v, L, 1 - m) for v in x])
    l = (
        a + np.array([partial(1.0 - v, L, M - 1) for v in x])
        if np.isfinite(M)
        else None
    )
    return u, l


def scan(s, a, x, t, L, m, M, tol):
    u, l = bounds(x, L, m, M)
    cold, key = drive(s, a, u, t - tol)
    hot, act = drive(s, a, l, t + tol) if l is not None else (np.nan, "")
    return dict(
        L=L,
        m=m,
        M=M,
        tol=tol,
        cold=cold,
        high=hot,
        c_phase=key,
        h_phase=act,
        too_hot=cold <= 0.0,
        too_cold=hot >= 0.0,
    )


def data():
    for i in c.IDS:
        q = c.DATA[i]
        yield str(i), q.s, q.a, np.array(q.x), q.t, q.width, "ledger"
    for i, j, src, g, x, t, w in sets():
        if g == "ledger":
            continue
        q = c.DATA[j]
        yield str(i), q.s, q.a, np.array([x, 1 - x]), t, w, g


def verify():
    v = []
    rng = np.random.default_rng(617)
    for i in range(500):
        L = 10 ** rng.uniform(-1, 4)
        a = root(L)
        z = rng.uniform(0.0, 1.0)

        def curv(t):
            y = np.clip(t, a, 1.0 - a)
            return 1 / (t * (1 - t)) - 1 / (y * (1.0 - y)) - abs(t - y) * L

        d = quad(
            lambda t: t * curv(t),
            0,
            z,
            points=[t for t in (a, 1.0 - a) if t < z],
            epsabs=1.0e-10,
        )[0]
        b = lower(z, L)
        assert -1.0e-9 <= b <= -log1p(-z) and abs(d - b) < 2.0e-9, (d, b)
        # positive m=0.2 floor plus random admissible excess quadratic and cubic
        k = rng.uniform(-0.5, 0.5)
        slope = rng.uniform(-1, 1) * min(1, L)
        D = -log1p(-z) + k * z * z / 2 + slope * z**3 / 3
        u, l = bounds(np.array([1.0 - z, z]), L, 0.2, 1.8)
        assert -u[0] <= D + 1.0e-9 and D <= -l[0] + 1.0e-9
        v.append(dict(z=z, L=L, a=a, D=b, difference=d - b))
    pd.DataFrame(v).to_csv(OUT / "absolute_tests.csv", index=False)


def test(q):
    i, s, a, x, t, w, g = q
    out = []
    base = dict(
        id=i, system=s + "-" + a, g=g, N=len(s), x=" ".join(map(str, x)), T=t, width=w
    )
    for L in (0.0, 6.0, 24.0, 100.0, 1000.0, 1.0e6):
        for m, M in [(0.0, np.inf), (0.0, 2.0), (0.25, 2.0), (0.50, 1.5), (0.75, 1.25)]:
            for tol in [10.0, 0.0] + (
                [w] if np.isfinite(w) and w not in (0.0, 10.0) else []
            ):
                out.append(dict(**base, **scan(s, a, x, t, L, m, M, tol)))
    return out


def run():
    from multiprocessing import Pool

    verify()
    with Pool(4) as pool:
        df = pd.DataFrame([v for a in pool.map(test, list(data())) for v in a])
    df.to_csv(
        OUT / "absolute.csv.gz", index=False, compression=dict(method="gzip", mtime=0)
    )
    rows = []
    for (l, m, M, t), p in df.query("g=='ledger' & (tol==10 or tol==0)").groupby(
        ["L", "m", "M", "tol"]
    ):
        for k, d in [("all", p), *p.groupby("N")]:
            q = d.loc[d.too_hot | d.too_cold]
            rows.append(
                dict(
                    L=l,
                    m=m,
                    M=M,
                    tol=t,
                    part=k,
                    n=len(d),
                    hot=d.too_hot.sum(),
                    cold=d.too_cold.sum(),
                    total=len(q),
                    systems=q.system.nunique(),
                    min_hot=d.cold.min(),
                    max_cold=d.high.max(),
                    ids=" ".join(q.id.to_list()),
                )
            )
    A = pd.DataFrame(rows)
    A.to_csv(OUT / "absolute_scores.csv", index=False)
    print(
        A.query("tol==10 & part=='all'")
        .drop(columns="ids")
        .round(1)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
