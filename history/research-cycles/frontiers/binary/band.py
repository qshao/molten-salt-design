"""Outer predictions for binary equilibria under prescribed shape information."""

from edge_contact import (
    FEEDS,
    contact,
    drive,
    brentq,
    np,
    pd,
    c,
    R,
    OUT,
    system,
    EUT,
    BINARY,
)
from edge_screen import input_for
from envelope import means, sharp
from count_law import orig
from caloric import heat
from functools import lru_cache
from multiprocessing import Pool
from nr_check import extract
from collections import defaultdict


@lru_cache(None)
def limits(r):
    s, a, T = r.s, r.a, r.T
    g = c.decompose.__globals__
    d, k, eta, *_ = g["interaction"](s, a, T)
    C = g["matrices"](g["C1"], s, a)
    A = 0.5 * eta * k[0] * k[1] * (d[0] - d[1]) ** 2
    h0, h1 = g["empirical"](s, a)
    h = np.array(h0) - T * np.array(h1)
    M = max(
        abs(6 * A * k[0] * k[1] * (k[0] - k[1]) / k**4 - 6 * (C[0, 1] - C[1, 0]))
    ) / (R * T)
    S = max(abs(6 * (h[2] - h[1]) - 24 * h[2] * np.array([0, 1]))) / (R * T)
    L = 3 * abs(np.diff(means(r)))[0]
    return L, M, S


def bounds(r):
    L, M, S = limits(r)
    return dict(minimum=L, two=2.0, six=6.0, twelve=12.0, large=24.0, parents=max(M, S))


@lru_cache(None)
def box(r, x, L):
    return (
        np.array([sharp(r, x, L, s) for s in [1.0, 0.0]]).T
        + r.gamma
        + np.log([x, 1 - x])
    )


@lru_cache(200000)
def transfer(r, x, t, kind):
    if kind == "reference":
        return (orig(r, x, t).mu(x) / t - orig(r, x, r.T).mu(x) / r.T) / R, 0.0
    if kind == "heat":
        return heat(r.s, r.a, x).mu(x) * (1 / t - 1 / r.T) / R, 0.0
    assert kind == "free"
    return 0.0, 5000.0 * abs(1 / t - 1 / r.T) / R


def endpoint(r, x, L, kind, side):
    aa = box(r, x, L)[side]

    def value(t):
        m, b = transfer(r, x, t, kind)
        return drive(r.s, r.a, aa + m, t)[0] + (2 * side - 1) * R * t * b

    if value(400.0) <= 0:
        return 400.0 if side == 0 else np.nan
    if value(1550.0) >= 0:
        return 1550.0 if side == 1 else np.nan
    return brentq(value, 400.0, 1550.0, xtol=1.0e-8)


def predict(r, x, L, kind):
    if L + 1e-10 < limits(r)[0]:
        return dict(status="inconsistent")
    low = endpoint(r, x, L, kind, 0)
    high = endpoint(r, x, L, kind, 1)
    if not low <= high + 1.0e-6:
        return dict(status="failure")
    return dict(status="range", low=low, high=high, width=high - low)


def direct(r, x, L, kind, t):
    # Minimum and maximum possible drives from the relaxed rectangle.
    m, b = transfer(r, x, t, kind)
    a, h = box(r, x, L)
    lo = drive(r.s, r.a, a + m, t)[0] / (R * t) - b
    hi = drive(r.s, r.a, h + m, t)[0] / (R * t) + b
    return lo, hi


def trial(row):
    i, j, x, T, U, dx, dataset = row
    r = contact(j, U - c.DATA[j].t, dx)
    out = []
    for k, L in bounds(r).items():
        for kind in ["reference", "free", "heat"]:
            if kind == "heat" and r.i in (4, 5):
                continue
            rec = predict(r, x, L, kind)
            if rec["status"] == "range":
                low = rec["low"]
                high = rec["high"]
                lowT = direct(r, x, L, kind, T - 10.0)
                highT = direct(r, x, L, kind, T + 10.0)
                rec.update(
                    low_upper=lowT[1],
                    high_lower=highT[0],
                    rejected=(lowT[1] <= 0.0 or highT[0] >= 0.0),
                    forced=(lowT[0] > 0.0 and highT[1] < 0.0),
                    outside=max(low - T, 0.0, T - high),
                    mid_error=(low + high) / 2 - T,
                    worst_error=max(T - low, high - T),
                )
            out.append(
                dict(
                    panel=dataset,
                    group=k,
                    thermal=kind,
                    i=i,
                    contact=j,
                    system=r.key,
                    x=x,
                    T=T,
                    U=r.T,
                    xcontact=r.x,
                    L=L,
                    L_min=limits(r)[0],
                    **rec,
                )
            )
    return out


def forecasts():
    base = [
        (
            i,
            input_for(i),
            c.DATA[i].x[0],
            c.DATA[i].t,
            c.DATA[input_for(i)].t,
            0.0,
            "binary",
        )
        for i in BINARY
        if i not in FEEDS and input_for(i) is not None
    ]
    extra = []
    u = extract()
    for name, T, v in [
        ("Holm", 940.15, 0.328),
        ("ORNL", 948.15, 0.27),
        ("early", 917.15, 0.33),
    ]:
        for i in range(441, 450):
            extra.append(
                (i, 507, c.DATA[i].x[0], c.DATA[i].t, T, v - 0.328, name + "_SP24")
            )
        for row in u[u.role == "upper"].itertuples():
            extra.append(
                (row.id, 507, row.x, row.observed, T, v - 0.328, name + "_ORNL")
            )
    with Pool(3) as p:
        rows = p.map(trial, base + extra)
    f = pd.DataFrame([v for sub in rows for v in sub])
    f.to_csv(OUT / "bands.csv", index=False)
    return f


def summarize(f):
    agg = []
    for (s, k, t), a in f.groupby(["panel", "group", "thermal"]):
        g = a[a.status == "range"]
        if len(g):
            agg.append(
                dict(
                    panel=s,
                    group=k,
                    thermal=t,
                    n=len(a),
                    covered=len(g),
                    width_median=g.width.median(),
                    max_width=g.width.max(),
                    inside=sum(g.outside <= 1e-6),
                    possible=sum(g.outside < 10),
                    sure=sum(g.worst_error < 10),
                    bad=sum(g.outside >= 10),
                    direct_bad=sum(g.rejected),
                    direct_forced=sum(g.forced),
                    max_outside=g.outside.max(),
                    mid_rms=np.mean(g.mid_error**2) ** 0.5,
                    mid_max=max(abs(g.mid_error)),
                )
            )
    z = pd.DataFrame(agg)
    z.to_csv(OUT / "band_summary.csv", index=False)
    print(
        z[(z.panel == "binary") & z.thermal.isin(["reference", "heat"])]
        .round(2)
        .to_string(index=False)
    )
    print(f.status.value_counts())
    return z


def constants():
    rows = []
    for i in FEEDS:
        r = contact(i)
        L, M, S = limits(r)
        a, b = means(r)
        rows.append(dict(id=i, system=r.key, L=L, M=M, S=S, A=a, B=b))
        for k, m in c.ps.controls().items():
            t = r.T
            y = np.array([1, -1])

            def kk(x):
                return y @ m.state(r.s, r.a, np.array([x, 1 - x]), t).h @ y / (R * t)

            deriv = [
                (kk(x + 1.0e-5) - kk(x - 1.0e-5)) / 2e-5
                for x in [1e-5, 0.3333, 0.6666, 1 - 1.0e-5]
            ]
            assert abs(max(abs(np.array(deriv))) - (S if k == "SP" else M)) < 0.01, (
                i,
                k,
                deriv,
                M,
                S,
            )
    pd.DataFrame(rows).to_csv(OUT / "edge_L.csv", index=False)


if __name__ == "__main__":
    constants()
    summarize(forecasts())
