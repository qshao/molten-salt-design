"""Alternative free energies of local motion in NaF-CsF. No parameter optimization."""

from itertools import product
from math import log
import mpmath as mp
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from analysis import OUT, D, R, l, LIQUIDS, Jet, solve
from equilibria import sp

key = "NC-F"
p = LIQUIDS[key]
c, te = p["x_e"], p["T_e"]
zc = c * (1 - c)
a, b = p["distance_angstrom"]
z = c * p["coordination"][0] + (1 - c) * p["coordination"][1]
N2 = 1 + z * z
N3 = N2 + z * (z - 1) ** 2
N4 = N3 + z * (z - 1) ** 3
beta = (a**3 - b**3) / (c * a**3 + (1 - c) * b**3)
amp = 3 * log(b / a)


def ln(x):
    return x.apply(np.log(x.v), 1 / x.v, -1 / x.v**2)


def motion(x, kind, n, m, k, power):
    Z = x * (1 - x)
    u = n / zc * (x - c) ** 2
    if kind == "harmonic":
        f = m / (2 * n) * Z / zc * ln(1 + u / (1 + k * (x - c)) ** 2)
    elif kind == "binary":
        v = -k * u
        e = np.exp(v.v)
        f = -m / n * Z / zc * ln((1 + v.apply(e, e, e)) / 2)
    elif kind == "rational":
        f = m / n * Z / zc * (1 - 1 / (1 + k * u))
    elif kind == "limited":
        f = m / (2 * n) * Z / zc * ln((1 + (1 + k) * u) / (1 + u))
    else:
        assert kind == "none"
        f = Jet(0.0)
    if power:
        j = power - 1
        f -= amp * Z * (x**j - c**j - j * c ** (j - 1) * (x - c))
    return f


def cases():
    yield "no_motion", "none", 0, 0, 0, 0
    for n in (16, 27):
        yield f"volume{n}", "none", 0, 0, 0, n
    for size, m, k in product(("two", "three", "147"), (1, 2, 3), (0, beta)):
        yield (
            f"harmonic_{size}_{m}_{int(k != 0)}",
            "harmonic",
            {"two": N2, "three": N3, "147": 147}[size],
            m,
            k,
            0,
        )
    for mode, k, m in product(("binary", "rational"), (0.5, 1, 2, 3), (1, 2, 3)):
        yield f"{mode}_{k}_{m}", mode, N3, m, k, 16
    for size, k, m in product(("three", "four", "937"), (1, 2, 3), (1, 2, 3)):
        n = {"three": N3, "four": N4, "937": 937}[size]
        name = "SEAM" if (size, k, m) == ("three", 1, 2) else f"limited_{size}_{k}_{m}"
        yield name, "limited", n, m, k, 27
    yield "motion_only", "limited", N3, 2, 1, 0
    yield "short_volume", "limited", N3, 2, 1, 16


def candidate(x):
    return motion(x, "limited", N3, 2, 1, 27)


def enclose(n=N3, k=1, m=2, power=27):
    # Outward-rounded enclosure of Gamma on contiguous closed intervals.
    iv = mp.iv
    iv.dps = 24
    C = iv.mpf(c)
    scale = iv.mpf(n) / iv.mpf(zc)
    j = power - 1
    limit = 1.0
    for index in range(1024):
        x = iv.mpf([index / 1024, (index + 1) / 1024])
        Z = x * (1 - x)
        u = scale * (x - C) ** 2
        up = 2 * scale * (x - C)
        w = m / (2 * iv.mpf(n) * iv.mpf(zc))
        f = w * (iv.log(1 + (1 + k) * u) - iv.log(1 + u))
        slope = k / ((1 + u) * (1 + (1 + k) * u))
        fp = w * slope * up
        fpp = (
            w
            * slope
            * (2 * scale - up**2 * (1 / (1 + u) + (1 + k) / (1 + (1 + k) * u)))
        )
        if power:
            f -= amp * (x**j - C**j - j * C ** (j - 1) * (x - C))
            fp -= amp * j * (x ** (j - 1) - C ** (j - 1))
            fpp -= amp * j * (j - 1) * x ** (j - 2)
        second = Z * fpp + 2 * (1 - 2 * x) * fp - 2 * f
        heat = (
            2 * p["H"][2]
            + 6 * p["H"][3] * x
            + p["strain"] * (2 * Z + 4 * (1 - 2 * x) * (x - C) - 2 * (x - C) ** 2)
        )
        g = 1 + Z * (heat / (R * iv.mpf([600, 1300])) + second)
        limit = min(limit, float(g.a))
    return limit


def root(x, f, check=False):
    h, _ = l.reference(p, Jet(x, 1))

    def drive(t, j):
        d = 1 - j - x
        y = x if not j else 1 - x
        return (
            l.fusion(p["salts"][j], t)
            + h.v
            + d * h.d
            + R * t * (log(y) + f.v + d * f.d)
        )

    j = int(x < c)
    t = brentq(drive, 600.0, 1300.0, args=(j,))
    if check:
        assert abs(drive(t, j)) < 1e-7 and drive(t, 1 - j) < 1e-7
    return t


def rms(e):
    return np.sqrt(np.mean(e**2))


def run():
    d = pd.read_csv(
        OUT / "ledger.csv", dtype={"id": str}, float_precision="round_trip"
    ).set_index("id")
    d["SP"] = [sp(k, x) for k, x in zip(d.system, d.x)]
    d["FTsalt"] = (
        pd.read_csv(D / "inputs/predictions.csv", dtype={"id": str})
        .query("name=='FTsalt'")
        .set_index("id")
        .prediction
    )
    d["archived_populations"] = [l.liquidus(k, x) for k, x in zip(d.system, d.x)]

    d["strain_only"] = [solve(k, x, entropy=False)["T"] for k, x in zip(d.system, d.x)]
    d["archived_two"] = [l.liquidus(k, x, 2) for k, x in zip(d.system, d.x)]
    assert d.FTsalt.notna().all()
    data = d[
        ["SP", "strain_only", "FTsalt", "archived_populations", "archived_two"]
    ].copy()
    desc = {}
    controlled = "SEAM"
    lo = enclose()
    print("Interval enclosure for two transverse modes:", lo)
    assert lo > 0
    mixed = d.system == key
    xx = np.linspace(0, 1, 5001)
    v = Jet(xx, 1.0)
    h, _ = l.reference(p, v)
    ref = 1 + xx * (1 - xx) * np.minimum(h.h / 600, h.h / 1300) / R
    for name, *params in cases():

        def val(x):
            return motion(x, *params)

        for x in (0, c, 1):
            f = val(Jet(x, 1.0))
            assert abs(f.v) < 1e-12 and (x != c or abs(f.d) < 1e-12)
        f = val(v)
        g = ref + xx * (1 - xx) * f.h
        desc[name] = dict(
            zip(["kind", "N", "m", "k", "power"], params),
            gamma_grid=min(g),
            gamma_c=1
            + zc * (l.reference(p, Jet(c, 1))[0].h / (R * te) + val(Jet(c, 1)).h),
        )
        data[name] = data.archived_populations.copy()
        data.loc[mixed, name] = [
            root(x, val(Jet(x, 1)), name == controlled) for x in d.x[mixed]
        ]
    np.testing.assert_allclose(
        data.no_motion[mixed], data.strain_only[mixed], rtol=0, atol=1e-8
    )
    points = d[["system", "source", "x", "observed"]].join(data)
    points.to_csv(OUT / "motion_temperatures.csv")
    summary = []
    for diagram, excluded in [("Lipkina", "SP_ref49"), ("SP", "Deadmore")]:
        group = d.source != excluded
        assert sum(group) == 104 and sum(group & mixed) == 35
        for name in data:
            e = (data[name] - d.observed)[group]
            r = dict(diagram=diagram, name=name, **desc.get(name, {}))
            for tag, rows in [("all", e), ("NaCs", e[mixed.loc[e.index]])]:
                r.update(
                    {
                        tag + "_rms": rms(rows),
                        tag + "_max": abs(rows).max(),
                        tag + "_worst": abs(rows).idxmax(),
                        tag + "_below": sum(abs(rows) < 10),
                    }
                )
            series = e[mixed.loc[e.index]].groupby(d.source).apply(rms)
            assert len(series) == 3
            r.update(equal_series_rms=rms(series), worst_series_rms=max(series))
            summary.append(r)
    df = pd.DataFrame(summary)
    by_source = []
    for source, rows in points[mixed].groupby("source"):
        for name in data:
            e = rows[name] - rows.observed
            by_source.append(
                dict(
                    name=name,
                    source=source,
                    n=len(e),
                    mean=e.mean(),
                    rms=rms(e),
                    worst=abs(e).max(),
                    below=sum(abs(e) < 10),
                )
            )
    pd.DataFrame(by_source).to_csv(OUT / "motion_sources.csv", index=False)
    sample = np.unique(np.r_[np.linspace(0.0001, 0.9999, 2001), c, d.x[mixed]])
    out = []
    for x in sample:
        f = candidate(Jet(x, 1))
        T = root(x, f, True)
        q = f.v + (1 - x) * f.d
        h, _ = l.reference(p, Jet(x, 1))
        gamma = 1 + x * (1 - x) * (h.h / (R * T) + f.h)
        out.append(dict(x=x, T=T, entropy_part=q, gamma=gamma, phi=f.v))
    curve = pd.DataFrame(out)
    assert np.all(np.diff(curve["T"]) * np.sign(sample[1:] + sample[:-1] - 2 * c) > 0)
    curve.to_csv(OUT / "motion_curve.csv", index=False)
    # The declared composition displacement is the same for both descriptions.
    for label, skip in [("Lipkina", "SP_ref49"), ("SP", "Deadmore")]:
        for model in ("archived_populations", controlled):
            rows = []
            for i, r in d[d.source != skip].iterrows():
                k, x = r.system, r.x
                eu = LIQUIDS[k]["x_e"]
                xs = [x - 0.002, x + 0.002]
                if xs[0] <= eu <= xs[1]:
                    xs.append(eu)

                def T(y):
                    if model == controlled and k == key:
                        return root(y, candidate(Jet(y, 1)), True)
                    return l.liquidus(k, y)

                rows.append(max(abs(T(y) - r.observed) for y in xs))
            mask = (df.diagram == label) & (df.name == model)
            df.loc[mask, ["shift_rms", "shift_max", "shift_below"]] = [
                rms(np.array(rows)),
                max(rows),
                sum(e < 10 for e in rows),
            ]
    df.to_csv(OUT / "motion_summary.csv", index=False)
    print(
        df[
            df.name.isin(
                [
                    "strain_only",
                    "SP",
                    "archived_populations",
                    "FTsalt",
                    "archived_two",
                    controlled,
                    "motion_only",
                    "volume27",
                    "short_volume",
                ]
            )
        ]
        .round(4)
        .to_string(index=False)
    )
    print("unstable by screening", sum(df.gamma_grid < 0) // 2)


if __name__ == "__main__":
    run()
