"""Check three thermodynamic derivatives, shape and transfer of the complete binary choices."""

from context42 import OUT, save, DATA, IDS, tables, compare, read, tangent, series, R
from face_exchange import predict, panel_scores
from chloride_score42 import props, best
from nacl42 import Chloride, NAMES, liquidus, invariant
import numpy as np


def validate():
    rows = []
    for name in NAMES:
        law = Chloride(name)
        for i in [486, 489, 491, 494, 520, 521, 663, 670]:
            q = DATA[i]
            s, a, x, t = q.s, q.a, np.array(q.x), q.t
            F = lambda x, t: law.state(s, a, x, t)
            g = F(x, t)
            R * t
            for d in tangent(x).T:
                h = 2.0e-5
                hi, lo = F(x + h * d, t), F(x - h * d, t)
                v = (hi.g - lo.g) / (2 * h)
                w = (hi.v - lo.v) / (2 * h)
                u = (hi.mu(x + h * d) - lo.mu(x - h * d)) / (2 * h)
                dt = 0.01
                gh, gl = F(x, t + dt), F(x, t - dt)
                H = g.g - t * (gh.g - gl.g) / (2 * dt)
                Cp = (gh.enthalpy - gl.enthalpy) / (2 * dt)
                y = dict(
                    model=name,
                    id=i,
                    grad=v - d @ g.v,
                    hessian=d @ (w - g.h @ d),
                    GD=x @ u,
                    euler=g.mu(x) @ x - g.g,
                    H=H - g.enthalpy,
                    Cp=Cp - g.cp,
                )
                assert max(abs(a) for a in list(y.values())[2:]) < 0.001, y
                rows.append(y)
    save(OUT / "chloride_derivatives.csv", rows)
    rows = []
    for name in NAMES:
        for t in (550.0, 750.0, 950.0, 1150.0, 1350.0):
            p = [props(name, r, t) for r in np.linspace(0.00001, 0.99999, 121)]
            a = np.array([v["ratio"] for v in p])
            c = np.array([v["cp"] for v in p])
            rows.append(
                dict(
                    model=name,
                    T=t,
                    min_curv=a.min(),
                    max_curv=a.max(),
                    cp_min=c.min(),
                    cp_max=c.max(),
                    max_abs_end_g=max(abs(p[j]["G"]) for j in (0, -1)),
                )
            )
    save(OUT / "chloride_curvature.csv", rows)
    print("min ratio", min(q["min_curv"] for q in rows))
    return rows


def shape():
    rows = []
    counts = []
    for name in NAMES:
        for solid in ["current", "Kang"]:
            y = []
            ri, ti, *_ = invariant(name, solid)
            for r in np.linspace(0.005, 0.995, 199):
                t, p, b, d = liquidus(name, r, solid)
                y.append(t)
                rows.append(
                    dict(
                        model=name,
                        solid=solid,
                        r=r,
                        pred=t,
                        phase=p,
                        impurity=b,
                        gap=-d,
                    )
                )
            switches = sum(
                q["phase"] != w["phase"] for q, w in zip(rows[-199:], rows[-198:])
            )
            z = np.diff(y)
            counts.append(
                dict(
                    model=name,
                    solid=solid,
                    switches=switches,
                    turns=sum(z[1:] * z[:-1] < 0),
                    minstep=z.min(),
                    maxstep=z.max(),
                    invariant_r=ri,
                    invariant_T=ti,
                )
            )
    save(OUT / "chloride_curves.csv", rows)
    save(OUT / "chloride_shapes.csv", counts)


def scores():
    ref = {}
    tab = []
    rows = []
    logs = []
    base = {
        r["id"]: r
        for r in read(OUT / "balance_temperatures.csv")
        if r["model"] == "study38"
    }
    for name in NAMES:
        tag = "study38" if name == "38" else "NR_" + name
        for i, s, a, x, t in series():
            r = base[i].copy()
            for k in r:
                if k in ["n_cations", "change_phase"]:
                    r[k] = int(r[k])
                elif k not in [
                    "id",
                    "model",
                    "system",
                    "phase",
                    "obs_phase",
                    "trial_y",
                ]:
                    r[k] = float(r[k])
            r["model"] = tag
            if "N" in s and "R" in s and a == "Cl":
                new = predict(Chloride(name), s, a, x, t)
                r.update(
                    delta_K=new["predicted_K"] - r["predicted_K"],
                    delta_drive=new["drive"] - r["drive"],
                    change_phase=int(new["phase"] != r["phase"]),
                    **new,
                )
                if name == "38":
                    assert abs(r["delta_K"]) < 1e-7
                rows.append(r)
            ref[i, tag] = r
        for scope, ids in [
            ("full", IDS),
            ("binary", [i for i in IDS if DATA[i].s == "NR" and DATA[i].a == "Cl"]),
            ("desc", [520, 521]),
            ("fit", [*range(486, 495), 513]),
            ("new", [*range(659, 674), 520, 521]),
        ]:
            logs.append(panel_scores(ref, tag, ids, scope))
        for i, s, a, x, t, width, src, mode, table, orig in tables():
            tab.append(
                dict(
                    **ref[i, tag],
                    width_K=width,
                    family=src,
                    mode=mode,
                    original=orig,
                    table=table,
                )
            )
    save(OUT / "chloride_transfer.csv", rows)
    save(OUT / "chloride_scores.csv", logs)
    save(OUT / "chloride_numerical.csv", compare(tab))
    for r in logs:
        if r["model"] in ("study38", "NR_SP", "NR_MQ6", "NR_" + best()):
            print(
                r["panel"],
                r["model"],
                round(r["rms_K"], 3),
                round(r["peak_K"], 3),
                r["below10"],
            )


if __name__ == "__main__":
    validate()
    shape()
    scores()
