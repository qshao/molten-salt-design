"""Fixed liquidus reconstruction and integrated thermodynamic-factor tests."""

from pathlib import Path
from math import log
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.integrate import quad
from calculator import historical as l
from calculator.historical import Jet, R, LIQUIDS

D = Path(__file__).resolve().parent
OUT = D / "results"
OUT.mkdir(exist_ok=True)
systems = list(LIQUIDS)


def solve(k, x, strain=True, entropy=True, modes=3):
    p = LIQUIDS[k]
    i = int(x < p["x_e"])
    salt = p["salts"][i]
    y = [x, 1 - x][i]
    h, s = l.reference(p, Jet(x, 1))
    if not strain:
        h = l.poly(p["H"], Jet(x, 1))
    f = l.correction(k, Jet(x, 1), modes) if entropy else Jet(0)
    a = 1 - i - x
    q = f.v + a * f.d
    H = h.v + a * h.d
    S = s.v + a * s.d - R * log(y) - R * q

    def residual(T):
        return l.fusion(salt, T) + H - T * S

    t = brentq(residual, p["T_min"], 1300, xtol=1e-11)
    g = 1 + x * (1 - x) * ((h.h / t - s.h) / R + f.h)
    A, B, C, E, F = l.DATA["fusion"][salt]
    dh = A - C * t * t - E * t + 2 * F / t + H
    return dict(
        T=t,
        partial=q,
        delta_Gamma=x * (1 - x) * f.h,
        Gamma=g,
        diss=dh,
        slope=R * t * t * g / (y * dh),
        change=R * t * f.v,
    )


def budget(k, i):
    p = LIQUIDS[k]
    w = p["x_e"] if i == 0 else 1 - p["x_e"]

    def f(y):
        z = l.correction(k, Jet(y if i == 0 else 1 - y, 1))
        return z.v + (1 - y) * (1 - 2 * i) * z.d, (1 - y) * z.h

    nodes = np.linspace(w, 1, 1001)
    d = np.array([f(y)[1] for y in nodes])
    splits = (
        [w]
        + [
            brentq(lambda u: f(u)[1], a, b)
            for a, b, r, s in zip(nodes, nodes[1:], d, d[1:])
            if r * s < 0
        ]
        + [1.0]
    )
    cuts = [
        quad(lambda u: f(u)[1], a, b, epsabs=1e-11)[0]
        for a, b in zip(splits, splits[1:])
    ]
    m = sum(abs(z) for z in cuts) / 2
    v = max(abs(f(u)[0]) for u in splits)
    assert abs(sum(cuts)) < 1e-9 and v <= m + 1e-9
    return dict(
        system=k,
        salt=p["salts"][i],
        w=w,
        area=m,
        max_partial=v,
        ratio=v / m if m else 0,
        closure=sum(cuts),
        parts=len(cuts),
    )


def main():
    df = pd.read_csv(
        D / "calculator/observations.csv",
        dtype={"id": str},
        float_precision="round_trip",
    )
    old = pd.read_csv(D / "inputs/predictions.csv", dtype={"id": str})
    calc = []
    for r in df.itertuples():
        k, x = r.system, r.x
        base = solve(k, x, True, False)
        ref = solve(k, x, False, False)
        z = solve(k, x)
        if k == "NC-F":
            two = solve(k, x, modes=2)["T"]
        else:
            two = z["T"]
        assert abs(z["T"] - l.liquidus(k, x)) < 1e-7
        q = old.query("name=='frozen' and id==@r.id and panel=='main'").iloc[0]
        assert abs(q.prediction - z["T"]) < 1e-5 and abs(q.observed - r.observed) < 1e-5
        dt = z["T"] - base["T"]
        a = LIQUIDS[k]
        i = int(x < a["x_e"])

        def integrand(T):
            A, B, C, E, F = l.DATA["fusion"][a["salts"][i]]
            h, _ = l.terms(k, x)
            return (A - C * T * T - E * T + 2 * F / T + h.v + (1 - i - x) * h.d) / (
                R * T * T
            )

        assert abs(quad(integrand, base["T"], z["T"])[0] - z["partial"]) < 1e-10
        assert max(l.state(k, x, z["T"])["liquid_minus_solid_J_mol"]) < 1e-6
        calc.append(
            dict(
                **r._asdict(),
                **z,
                anchored=ref["T"],
                strain=base["T"],
                two=two,
                delta=dt,
                linear=z["partial"] * R * base["T"] ** 2 / base["diss"],
                SP=old.query(
                    "name=='SP' and id==@r.id and panel=='main'"
                ).prediction.iloc[0],
            )
        )
    a = pd.DataFrame(calc).drop(columns="Index")
    a.to_csv(OUT / "states.csv", index=False)
    for filename, panel in [
        ("archive_steps.csv", a),
        ("steps.csv", a[a.source != "SP_ref49"]),
    ]:
        rows = []
        for name in ["SP", "anchored", "strain", "two", "T"]:
            for k, b in [("all", panel), *panel.groupby("system")]:
                e = b[name] - b.observed
                rows.append(
                    dict(
                        law=name,
                        system=k,
                        rms=np.sqrt(np.mean(e**2)),
                        worst=abs(e).max(),
                        hits=sum(abs(e) < 10),
                        over=sum(abs(e) > 20),
                        sse=sum(e**2),
                    )
                )
        s = pd.DataFrame(rows)
        s.to_csv(OUT / filename, index=False)
    print(s.round(3).to_string(index=False))
    print(a.iloc[abs(a.delta).nlargest(5).index].round(5).to_string(index=False))
    print(
        a[a.id.isin(["O6", "55", "57", "69", "163", "164"])]
        .round(4)
        .to_string(index=False)
    )
    print("linear discrepancy", abs(a.linear - a.delta).max())
    b = pd.DataFrame([budget(k, i) for k in systems for i in range(2)])
    print(b.to_string(index=False))
    b.to_csv(OUT / "areas.csv", index=False)
    profiles = []
    for k, p in LIQUIDS.items():
        c = p["x_e"]
        for x in np.unique(np.r_[np.arange(1, 1000) * 0.001, c]):
            z = solve(k, x)
            zero = solve(k, x, True, False)
            profiles.append(
                dict(
                    system=k,
                    x=x,
                    **z,
                    zero=zero["T"],
                    dT=z["T"] - zero["T"],
                    Gamma0=zero["Gamma"],
                    factor_c_temp=l.state(k, x, p["T_e"])["Gamma"],
                )
            )
        for x in (0, c, 1):
            f = l.correction(k, Jet(x, 1))
            assert abs(f.v) < 1e-10 and (x != c or abs(f.d) < 1e-10)
        print(k, l.state(k, c, p["T_e"])["liquid_minus_solid_J_mol"])
    v = pd.DataFrame(profiles)
    v.to_csv(OUT / "profiles.csv", index=False)
    for k, g in v.groupby("system"):
        print(
            k,
            "profile extremes",
            g.dT.min(),
            g.dT.max(),
            "peak G change",
            max(abs(g.change)),
        )
        assert min(g.Gamma) > 0 and min(g.diss) > 0
        j = g["T"].values
        assert (np.diff(j[: np.argmin(j) + 1]) < 0).all() and (
            np.diff(j[np.argmin(j) :]) > 0
        ).all()


if __name__ == "__main__":
    main()
