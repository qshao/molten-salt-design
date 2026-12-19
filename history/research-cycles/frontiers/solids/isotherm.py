"""A window bound using a single comparison temperature, no fixed liquid or solid."""

from ceiling import (
    ledger,
    groups,
    shift,
    feeds,
    np,
    pd,
    binary,
    maxmin,
    OUT,
    c,
    R,
    Pool,
    brentq,
)
from scipy.optimize import minimize_scalar
from functools import lru_cache
from pixels import stress


def edges(j, g, dt, m=0.0):
    B, u, s = feeds(j, g, dt)
    y = np.array(j.x)
    for L in sorted(set(i.t + shift(i, dt) for i in u)):
        cold = [i for i in u if i.t + shift(i, dt) <= L]
        x = np.array([i.x for i in cold])
        if len(y) == 2 and not m:
            S = binary(y[0], x[:, 0], np.ones(len(x)))[0]
        else:
            S = maxmin(x, y, np.ones(len(x)), atol=5e-8, m=m)[0]
        yield L, max(0.0, S), [v.i for v in cold]


@lru_cache(50000)
def depth(a):
    # min (a+u-log(1+u))/u, with u=T/C-1
    if a <= 0:
        return 0.0
    return brentq(
        lambda v: np.log1p(v) - v / (1 + v) - a,
        0.0,
        max(1.0, np.exp(1 + a)),
        xtol=1.0e-14,
    )


def upper(L, S, T, M, H):
    if T <= L:
        return np.inf
    if S == 0:
        return 0.0
    a = R * M * S / H
    o = depth(a)
    v = min(o, (T - L) / L)
    return T * H * (a + v - np.log1p(v)) / v


def limit(edges, a, b, M, H, parts=1):
    opt = []
    for x, y in zip(np.linspace(a, b, parts + 1), np.linspace(a, b, parts + 1)[1:]):
        best = (np.inf, None, None, None)
        for L, S, ids in edges:
            val = max(upper(L, S, x, M, H), upper(L, S, y, M, H))
            if val < best[0]:
                best = val, L, S, " ".join(ids)
        opt.append(best)
    return max(opt, key=lambda a: a[0])


def binary_task(arg):
    j, g, dt, m = arg
    T = j.t
    d = shift(j, dt)
    z = []
    bounds = list(edges(j, g, dt, m))
    for M, H in [(1.0, 100.0), (2.0, 100.0), (3.0, 150.0), (6.0, 200.0)]:
        top, L, S, ids = limit(bounds, T - d, T + d, M, H, parts=8)
        z.append(
            dict(
                j=j.i,
                s=j.s + "-" + j.a,
                dt=dt,
                m=m,
                M=M,
                Cp=H,
                left=T - d,
                right=T + d,
                bound=top,
                cut=L,
                S=S,
                ids=ids,
            )
        )
    return z


def verify():
    rng = np.random.default_rng(2)
    for i in range(200):
        a = rng.uniform(0.0001, 0.1)
        T = rng.uniform(850, 1150)
        L = T - rng.uniform(1.0, 200.0)
        H = 120.0

        def f(t):
            return T * H * (a + T / t - 1 - np.log(T / t)) / (T / t - 1)

        best = upper(L, a * H / R, T, 1.0, H)
        ref = minimize_scalar(f, bounds=(L, T - 0.00001), method="bounded").fun
        assert abs(best - ref) < 0.002 * best and best <= ref + 0.00001
        b = T + 20.0
        end = max(best, upper(L, a * H / R, b, 1.0, H))
        assert (
            max(upper(L, a * H / R, u, 1.0, H) for u in np.linspace(T, b, 21))
            <= end + 0.0001
        )


def pixelstress():
    from pixels import data

    d = data()
    rows = []
    for dp, da in [(0, 0), (1, 1), (2, 2), (4, 2), (6, 2)]:
        for assay in [0.0, 0.001, 0.0025, 0.005, 0.01]:
            for dt in [0.0, 2.0, 5.0, 10.0]:
                q = stress(dp, da, assay, dt, True)
                L = q["Acold"]
                a = q["Bhot"]
                b = d[57].t + 10 + dt + (dp + da) * 500 / 1302.0
                S = q["pair"] * 1000.0 * q["min_inv"] / R
                for M, H in [(1.0, 100.0), (2.0, 100.0), (3.0, 150.0), (6.0, 200.0)]:
                    hi = max(upper(L, S, t, M, H) for t in (a, b))
                    rows.append(
                        dict(
                            px=dp,
                            axis=da,
                            assay=assay,
                            thermal=dt,
                            M=M,
                            cp=H,
                            Acold=L,
                            Bmin=a,
                            Bmax=b,
                            S=S,
                            upper=hi,
                        )
                    )
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "isotherm_nc.csv", index=False)
    print(
        f[(f.px == 2) & (f.thermal.isin([0.0, 5.0])) & (f.M == 2.0)][
            ["assay", "thermal", "S", "upper"]
        ].round(5)
    )


def run():
    verify()
    tasks = []
    for g in groups(ledger()):
        for j in g:
            if len(j.x) == 2:
                for dt in [10, "wide"]:
                    tasks.append((j, g, dt, 0.0))
            if int(j.i) in [750, 751, 737, 738, 739]:
                for dt in [10, 12]:
                    for m in [0.0, 0.15, 0.3, 0.5, 0.7, 0.9]:
                        tasks.append((j, g, dt, m))
    with Pool(3) as pool:
        r = pool.map(binary_task, tasks)
    f = pd.DataFrame([v for a in r for v in a])
    f.to_csv(OUT / "isotherm.csv", index=False)
    z = f[(f.dt == 10) & (f.M == 2)]
    print(
        z[(z.bound < 5000) | (z.j.isin(["750", "751"]))][
            ["j", "m", "bound", "cut", "S"]
        ]
        .round(5)
        .to_string(index=False)
    )
    pixelstress()


if __name__ == "__main__":
    run()
