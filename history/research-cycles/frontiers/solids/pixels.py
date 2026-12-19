"""Precision of the direct NaF-CsF comparison, no double counting."""

from ceiling import compute, ledger, groups, np, pd, R, OUT, product, MODELS, c
from support import partial
from itertools import combinations


def data():
    g = next(v for v in groups(ledger()) if v[0].s == "NC" and v[0].a == "F")
    return {int(i.i): i for i in g}


def stress(dp, da, assay=0.0, dT=0.0, shared=True):
    rows = []
    for p, q, a, b in product(*[(-v, v) for v in (dp, dp, da, da)]):
        A = 1310.0 - (827 + q - 19.5 - a) * 500 / (1302 + b - a) + dT
        B = 1290.0 - (704 + p - 19.5 - a) * 500 / (1302 + b - a) - dT
        x = (2101.5 + b - 1356 - q) / (1865 + b - a)
        y = (2101.5 + b - 1355 - p) / (1865 + b - a)
        rows.append([x, y, A, B, 1 / A - 1 / B])
    x, y, A, B, sep = np.array(rows).T
    if shared:
        d = min(sep)
        z = max(np.log((y + assay) / (x - assay)))
        w = max(np.log((1 - x + assay) / (1 - y - assay)))
        margin_min = min((y - x) - 2 * assay)
    else:
        d = 1 / max(A) - 1 / min(B)
        z = np.log((max(y) + assay) / (min(x) - assay))
        w = np.log((1 - min(x) + assay) / (1 - max(y) - assay))
        margin_min = min(y) - max(x) - 2 * assay
    f = R * 0.001 / d if d > 0 else np.inf
    pair = max(z, w) * f
    return dict(
        px=dp,
        axis=da,
        shared=shared,
        assay=assay,
        dT=dT,
        smallest_separation=margin_min,
        min_inv=d,
        Na=max(0.0, z) * f,
        Cs=max(0.0, w) * f,
        pair=pair,
        M5=5 / pair,
        M10=10 / pair,
        M20=20 / pair,
        Acold=max(A),
        Bhot=min(B),
    )


def comparison(d):
    rows = []
    for k, m in MODELS.items():
        for j, t in product([57, 69, 78], np.arange(980.0, 1041.0, 5.0)):
            q = d[j]
            x = np.array(q.x)
            z = m.state(q.s, q.a, x, t)
            v = np.array([1.0, -1.0])
            rel = 1 + x[0] * x[1] * v @ z.h @ v / (R * t)

            def f(t):
                return (
                    np.array(list(c.ps.drives(q.s, q.a, m(q.s, q.a, x, t), t).values()))
                    / t
                )

            h = (f(t - 0.01) - f(t + 0.01)) * t * t / 0.02
            rows.append(
                dict(
                    k=k,
                    i=j,
                    T=t,
                    x=x[0],
                    M=rel,
                    heat_N=h[0],
                    heat_C=h[1],
                    v_N=h[0] / rel,
                    v_C=h[1] / rel,
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "nc_control.csv", index=False)


def run():
    g = data()
    comparison(g)
    assert (
        abs((2101.5 - 1355) / 1865 - g[57].x[0]) < 1e-12
        and abs((2101.5 - 1356) / 1865 - g[69].x[0]) < 1e-12
    )
    assert (
        abs(1300 - (704 - 19.5) * 500 / 1302 - g[57].t) < 1e-10
        and abs(1300 - (827 - 19.5) * 500 / 1302 - g[69].t) < 1e-10
    )
    z = pd.DataFrame(
        stress(dp, da, a, d, s)
        for dp, da in [(0, 0), (1, 1), (2, 2), (4, 2), (6, 2), (8, 2)]
        for a, d, s in product(
            [0.0, 0.0005, 0.001, 0.0025, 0.005, 0.01],
            [0.0, 2.0, 5.0, 10.0, 12.0],
            [True, False],
        )
    )
    z.to_csv(OUT / "nc_stress.csv", index=False)
    print(
        z[z.shared & (z.dT == 0) & z.assay.isin([0.0, 0.005])][
            ["px", "axis", "assay", "Na", "Cs", "pair", "M5", "M10", "M20"]
        ]
        .round(3)
        .to_string(index=False)
    )
    rec = []
    for i in range(52, 64):
        for key in ("SP", "square", "upper", "all", "modern", "historic"):
            ids = [
                v
                for v in g.values()
                if not (
                    key == v.source
                    or (key == "modern" and v.source in ("square", "SP"))
                    or (key == "historic" and v.source == "upper")
                )
            ]
            rec.append(dict(omit=key, **compute(g[i], ids, 10)))
    pd.DataFrame(rec).to_csv(OUT / "nc_omit.csv", index=False)


if __name__ == "__main__":
    run()
