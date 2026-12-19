"""Source withholding, scans, liquid activity and solid effects for NaCl-RbCl."""

from context42 import DATA, IDS, OUT, save, R, read, upper, Model, ALL, INPUT
from nacl42 import (
    NAMES,
    CHOICES,
    Chloride,
    calc,
    invariant,
    liquidus,
    coexist,
    table2,
    archived,
    brentq,
)
from chloride_source42 import figure
import numpy as np


def samples(r, t):
    return np.array([1 - r, r]), t


def props(name, r, t):
    x = np.array([1 - r, r])
    q = Chloride(name).state("NR", "Cl", x, t)
    u = np.array([-1.0, 1.0])
    return dict(
        heat=q.enthalpy,
        G=q.g,
        entropy=(q.enthalpy - q.g) / t,
        cp=q.cp,
        activity=x[0] * np.exp(q.mu(x)[0] / (R * t)),
        ratio=1 + r * (1 - r) * u @ q.h @ u / (R * t),
    )


def rms(v):
    return np.mean(np.square(v)) ** 0.5


def other():
    rows = []
    stats = []
    for n in NAMES:
        for f, k, t in [(8, "heat", 1083.15), (9, "activity", 1138.15)]:
            tab = []
            for q in figure(f):
                r = q["x_Rb"]
                v = q["value"]
                p = props(n, r, t)
                p0 = p[k]
                dev = p0 - v
                px = 4
                dx = px * abs(q["dx_pixel"])
                dy = px * abs(q["dy_pixel"])
                y = [props(n, r + w, t)[k] for w in [-dx, 0, dx]]
                closest = max(0.0, min(y) - v - dy, v - dy - max(y))
                tab.append(
                    dict(
                        model=n,
                        quantity=k,
                        T=t,
                        x_Rb=r,
                        obs=v,
                        pred=p0,
                        err=dev,
                        d4=closest,
                        muerr=R * t * np.log(p0 / v) if f == 9 else "",
                        err_literal=p0 - 1000 * v if f == 8 else "",
                        **p,
                    )
                )
            rows += tab
            stats.append(
                dict(
                    model=n,
                    quantity=k,
                    n=len(tab),
                    rms=rms([q["err"] for q in tab]),
                    peak=max(abs(q["err"]) for q in tab),
                    relative=100 * np.mean([abs(q["err"] / q["obs"]) for q in tab]),
                    d4_rms=rms([q["d4"] for q in tab]),
                    compatible=sum(q["d4"] == 0 for q in tab),
                    literal_rms=rms([q["err_literal"] for q in tab]) if f == 8 else "",
                    mu_rms=rms([q["muerr"] for q in tab]) if f == 9 else "",
                    **props(n, 0.50, t),
                )
            )
    save(OUT / "chloride_caloric.csv", rows)
    save(OUT / "chloride_other.csv", stats)


def pure():
    rows = []
    for std in ["orig", "table", "minus"]:
        for j in [0, 1]:
            g = [archived, table2, lambda t: table2(t, -1)][
                ["orig", "table", "minus"].index(std)
            ]
            t = brentq(lambda t: g(t)[j], 850, 1200)
            dt = 0.01
            rows.append(
                dict(
                    std=std,
                    salt=["NaCl", "RbCl"][j],
                    T=t,
                    dG1074=g(1074.0)[j],
                    Hfus=-t * (g(t + dt)[j] - g(t - dt)[j]) / (2 * dt),
                )
            )
    save(OUT / "chloride_standard.csv", rows)
    rows = []
    for sol in ["current", "relax", "Kang", "Kcap", "pure"]:
        for t in [788.15, 823.15]:
            d, y = coexist(t, sol)
            rows.append(
                dict(sol=sol, T=t, y_Rb_alpha=y[0], y_Na_beta=y[1], muN=d[0], muR=d[1])
            )
    save(OUT / "chloride_solubility.csv", rows)


def trials():
    for n in NAMES:
        for solid in ["current", "Kang", "pure", "Kcap", "relax"]:
            yield n, solid, "orig"
        if n in ["38", "SP", "MQ6", "MQ4", "MQ12"]:
            for std in ["table", "minus"]:
                yield n, "Kang", std


def record(n, solid, std):
    meta = dict(model=n, solid=solid, std=std)
    r0, t0, ar, bn = invariant(n, solid, std)
    test = []
    for i in [i for i in IDS if DATA[i].s == "NR" and DATA[i].a == "Cl"]:
        q = DATA[i]
        r = q.x[1]
        t, phase, y, other = liquidus(n, r, solid, std)
        d, w = calc(n, r, q.t, solid, std)
        if n in ["38", "SP"] and solid == "current" and std == "orig":
            testval = upper(Model() if n == "38" else Model(ALL, ()), q.s, q.a, q.x)[0]
            assert abs(testval - t) < 1e-6
        test.append(
            dict(
                **meta,
                id=i,
                source=q.source,
                tag=q.tag,
                x_Rb=r,
                obs=q.t,
                pred=t,
                e=t - q.t,
                phase=phase,
                impurity=y,
                other=other,
                obs_a=d[0],
                obs_b=d[1],
                y_a=w[0],
                y_b=w[1],
            )
        )
    assert len(test) == 25
    logs = []
    for key, sub in [
        ("1970", [u for u in test if u["source"] != "Kang"]),
        ("2022", [u for u in test if u["source"] == "Kang"]),
        ("heat", [u for u in test if u["tag"] == "kang_heat"]),
        ("cool", [u for u in test if u["tag"] == "kang_cool"]),
        ("all", test),
    ]:
        e = np.array([u["e"] for u in sub])
        u = sub[np.argmax(abs(e))]
        logs.append(
            dict(
                **meta,
                source=key,
                n=len(e),
                RMS=rms(e),
                peak=max(abs(e)),
                id=u["id"],
                below10=sum(abs(e) < 10),
                above40=sum(abs(e) > 40),
                bias=e.mean(),
                equal_feed=np.mean(
                    [
                        np.mean([w["e"] ** 2 for w in sub if w["x_Rb"] == v])
                        for v in sorted(set(w["x_Rb"] for w in sub))
                    ]
                )
                ** 0.5,
                invariant_x=r0,
                invariant_T=t0,
                alpha=ar,
                beta=bn,
            )
        )
    return test, logs


def onset():
    rows = []
    for k, q in enumerate(read(INPUT / "kang.csv")):
        r = float(q["Rb_percent"]) / 100
        for side in ["heat", "cool"]:
            s = q["solid_" + side]
            if s == "-" or "*" in s:
                continue
            for m in ["38", "SP", "MQ6", *CHOICES]:
                for sol in ["current", "Kang"]:
                    _, te, a, b = invariant(m, sol)
                    t = float(s) + 273.15
                    rows.append(
                        dict(
                            model=m,
                            sol=sol,
                            side=side,
                            x_Rb=r,
                            obs=t,
                            te=te,
                            err=te - t,
                            between=int(a <= r <= 1 - b),
                        )
                    )
    save(OUT / "chloride_onset.csv", rows)


def best():
    # Precedence by the held-in peak, then RMS, then name.
    return min(
        (float(q["peak"]), float(q["RMS"]), q["model"])
        for q in read(OUT / "chloride_stats.csv")
        if q["solid"] == "current"
        and q["std"] == "orig"
        and q["source"] == "1970"
        and q["model"] in CHOICES
    )[2]


def main():
    pure()
    other()
    rows = []
    scores = []
    for p in trials():
        r, s = record(*p)
        rows += r
        scores += s
    save(OUT / "chloride_events.csv", rows)
    save(OUT / "chloride_stats.csv", scores)
    print("selected", best())
    onset()
    for q in scores:
        if (
            q["model"] in ["SP", "38", "MQ6", best()]
            and q["std"] == "orig"
            and q["solid"] in ["current", "Kang"]
            and q["source"] in ["1970", "2022"]
        ):
            print(
                q["model"],
                q["solid"],
                q["source"],
                round(q["RMS"], 3),
                round(q["peak"], 3),
                q["below10"],
                q["id"],
            )


if __name__ == "__main__":
    main()
