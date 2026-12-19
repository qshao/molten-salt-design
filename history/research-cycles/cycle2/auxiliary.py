"""Activity, pressure and thermal tests with unchanged comparison operators."""

import numpy as np
from context41 import R, read, save, INPUT, OUT, fmt
from surfaces import variants
from environments import catalog
from third36 import host, T, U, pure_pressure, vapor
from validation36 import weighted_slope
from scipy.optimize import brentq


def pureCp():
    refs = {r["salt"]: float(r["Cp1300"]) for r in read(INPUT / "janaf.csv")}
    t, h = np.array(
        [
            [float(r["T"]), 4.184 * float(r["H_cal_mol"])]
            for r in read(INPUT / "kaylor.csv")
            if r["phase"] == "liquid"
        ]
    ).T
    refs["RbF"] = weighted_slope(t, h, np.ones_like(t))
    return refs


def thermal_data(m, name):
    rows = []

    def entry(s, a, x, series, target, predict, width, unit, t1, t2):
        rows.append(
            dict(
                model=name,
                series=series,
                system=s + "-" + a,
                x_first=x,
                T_low=t1,
                T_high=t2,
                target=target,
                predicted=predict,
                width=width,
                unit=unit,
                error=predict - target,
                scaled=(predict - target) / width if width else "",
                inside=int(abs(predict - target) <= width) if width else "",
            )
        )

    for a, file in [("F", "observations"), ("Cl", "drop")]:
        for r in read(INPUT / (file + ".csv")):
            if a == "Cl":
                x = float(r["xLi"]) / (float(r["xLi"]) + float(r["xK"]))
            else:
                x = float(r["x"])
            t = float(r["T"])
            H = m.state("LK", a, np.array([x, 1 - x]), t).enthalpy
            entry(
                "LK",
                a,
                x,
                "heat_" + a,
                float(r["H"]),
                H,
                float(r["width"]),
                "J/mol",
                t,
                t,
            )
    for r in read(INPUT / "na_activity.csv"):
        t = float(r["T"])
        x = float(r["xNa"])
        b = np.array([x, 1 - x])
        mu = m.state("NK", "Cl", b, t).mu(b)[0]
        entry(
            "NK",
            "Cl",
            x,
            "EMF_" + r["source"],
            1000 * float(r["muE_kJ"]),
            mu,
            "",
            "J/mol",
            t,
            t,
        )
    cp = pureCp()
    for r in read(INPUT / "printed_slopes.csv"):
        key = r["j"]
        x = float(r["xLi"])
        if x == 0:
            continue
        partner = {"2": "K", "3": "Rb", "4": "Cs"}[key]
        s = "L" + partner[0]
        t, h, sd = np.array(
            [
                [float(q[k]) for k in ("T", "H", "sd")]
                for q in read(INPUT / "beilmann.csv")
                if q["j"] == key and float(q["xLi"]) == x
            ]
        ).T
        weights = 1 / sd**2
        H = np.array([m.state(s, "F", np.array([x, 1 - x]), u).enthalpy for u in t])
        base = cp["LiF"] * x + (1 - x) * cp[partner + "F"]
        slope = weighted_slope(t, base * t + H, weights)
        entry(
            s,
            "F",
            x,
            "Cp_slope",
            float(r["Cp"]),
            slope,
            float(r["scale"]),
            "J/mol/K",
            min(t),
            max(t),
        )
        rows[-1]["unused"] = weighted_slope(t, h, weights)
    return rows


def heat():
    ms = variants()
    rows = []
    scores = []
    for name in ["study38", "SP"]:
        v = thermal_data(ms[name], name)
        rows.extend(v)
        for series in sorted(set(q["series"] for q in v)):
            cut = [q for q in v if q["series"] == series]
            a = np.array([r["error"] for r in cut])
            y = [abs(r["error"]) - r["width"] for r in cut if r["width"]]
            scores.append(
                dict(
                    model=name,
                    series=series,
                    n=len(cut),
                    unit=cut[0]["unit"],
                    rms=np.sqrt(np.mean(a * a)),
                    peak=max(abs(a)),
                    bias=np.mean(a),
                    widths=len(y),
                    inside=sum(t <= 0 for t in y),
                    outside=max([0.0] + y) if y else "",
                )
            )
    for r in rows:
        r["slope_check"] = r.pop("unused", "")
    save(OUT / "aux_thermal.csv", rows)
    save(OUT / "aux_thermal_scores.csv", scores)
    return scores


def against_correlations():
    data = read(INPUT / "sangster.csv") + read(INPUT / "rb_sp.csv")
    ms = variants()
    summaries = []
    rows = []
    for item in data:
        t = item.get("T_cal", item.get("Tcal", ""))
        if not t:
            continue
        s, a = item["s"], item["a"]
        err = []
        for x in np.arange(1, 20) / 20:
            q = np.array([x, 1 - x])
            v = [ms[tag].state(s, a, q, float(t)) for tag in ["study38", "SP"]]
            error = v[0].enthalpy - v[1].enthalpy
            rows.append(
                dict(
                    system=s + "-" + a,
                    eq=item["eq"],
                    x=x,
                    T=t,
                    assessed=v[1].enthalpy,
                    model=v[0].enthalpy,
                    difference=error,
                )
            )
            err.append(error)
        summaries.append(
            dict(
                system=s + "-" + a,
                eq=item["eq"],
                T=t,
                n=19,
                rms=np.sqrt(np.mean(np.square(err))),
                peak=max(map(abs, err)),
                bias=np.mean(err),
                equimolar=err[9],
            )
        )
    save(OUT / "aux_assessed.csv", rows)
    save(OUT / "aux_assessed_scores.csv", summaries)
    return summaries


def pressures(ms, prefix="aux_"):
    rows = []
    for name, m in ms.items():
        x = host(U)
        mu = m("LNKC", "F", x, T)[-1]
        a = np.exp(mu / (R * T))
        for key in ("piecewise", "first", "thesis"):
            p, d = pure_pressure(key)

            def P(u):
                return u * (p + 2 * d * u)

            low, mid, hi = [
                brentq(lambda u: P(u) - v, 0.0, 1.0) for v in (0.502, 0.520, 0.538)
            ]
            if key == "piecewise":
                assert abs(P(a) - vapor(m)) < 1e-10
            rows.append(
                dict(
                    model=name,
                    ref=key,
                    T=T,
                    x=fmt(x),
                    pure_P1=p,
                    pure_P2=d,
                    act=a,
                    gamma=a / U,
                    predicted_Pa=P(a),
                    err_Pa=P(a) - 0.52,
                    inside=int(abs(P(a) - 0.52) <= 0.018),
                    excess_mu=R * T * np.log(a / U),
                    needed_low=R * T * np.log(low / U),
                    needed_high=R * T * np.log(hi / U),
                    change=R * T * np.log(mid / a),
                    mono=p * a,
                    dimer=2 * d * a * a,
                )
            )
    save(OUT / (prefix + "vapor.csv"), rows)
    return rows


def signature(ms, prefix="aux_"):
    rows = []
    for seq, x, t in [
        ("LKR", [0.43333333333333335, 0.2966666666666667, 0.27], 724.15),
        ("LKR", [0.43333333333333335, 0.2966666666666667, 0.27], 1050.0),
        ("NKR", [0.21, 0.05, 0.74], 904.15),
        ("NKR", [0.21, 0.05, 0.74], 1100.0),
        ("LNKC", host(0.043), 900.0),
        ("LNKC", host(0.043), 1100.0),
    ]:
        for name, m in ms.items():
            b = np.array(x)
            v = m.state(seq, "F", b, t)
            rows.append(
                dict(
                    model=name,
                    system=seq + "-F",
                    x=fmt(b),
                    T=t,
                    G=v.g,
                    H=v.enthalpy,
                    S=(v.enthalpy - v.g) / t,
                    Cp=v.cp,
                    mu=fmt(v.mu(b)),
                )
            )
    save(OUT / (prefix + "signature.csv"), rows)


if __name__ == "__main__":
    for r in heat():
        print(*[round(v, 3) if isinstance(v, float) else v for v in r.values()])
    for r in against_correlations():
        if r["system"] in ("LR-F", "NR-F", "KR-F", "LC-Cl"):
            print(r["system"], round(r["rms"]), round(r["peak"]), round(r["equimolar"]))
    ms = {**variants(), **catalog()}
    pressures(ms)
    signature(ms)
