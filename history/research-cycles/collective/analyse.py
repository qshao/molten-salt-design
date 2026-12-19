"""Thermodynamic diagnostics only. The frozen event ledger is never extended."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cycle12"))
from loops import ps, brentq  # noqa: E402

MATH = HERE.parents[1] / "mathematical-thermodynamics"
INPUT = HERE / "inputs"
OUTPUT = HERE / "results"
M = {
    "LiF": 25.938,
    "NaF": 41.988,
    "KF": 58.0967,
    "LiCl": 42.39,
    "NaCl": 58.443,
    "KCl": 74.5513,
    "CsCl": 168.36,
}
S = {
    "FLiNaK": (
        "LNK",
        "F",
        ["LiF", "NaF", "KF"],
        [0.465, 0.115, 0.42],
        [0.479, 0.115, 0.406],
    ),
    "NaCl-KCl": ("NK", "Cl", ["NaCl", "KCl"], [0.5, 0.5], [0.501, 0.499]),
}


def write(name, rows):
    pd.DataFrame(rows).to_csv(
        OUTPUT / (name + ".csv"), index=False, float_format="%.10g"
    )


def volume():
    rows = []
    for table, g in pd.read_csv(INPUT / "density.csv").groupby("table", sort=False):
        a, b = g.A.iloc[0], g.B.iloc[0]
        x = g.xA.to_numpy()
        assert x[0] == 1 and x[-1] == 0 and all(np.diff(x) < 0)
        A = x * M[a]
        B = (1 - x) * M[b]
        rho = g.rho_g_cm3.to_numpy()
        ref = A / rho[0] + B / rho[-1]
        ve = (A + B) / rho - ref
        assert max(abs(ve[[0, -1]])) < 1e-12
        results = dict(
            table=table,
            salts=a + "-" + b,
            T_K=g.T_K.iloc[0],
            xA=x,
            VE_cm3mol=ve,
            percent=100 * ve / ref,
        )
        for name, d in [("scale", g.scale.to_numpy() + 0.0005), ("stress", rho * 0.01)]:
            for sign, key in [(-1, "lo"), (1, "hi")]:
                edge = rho + sign * d
                results[name + "_" + key] = (
                    (A + B) / (rho - sign * d) - A / edge[0] - B / edge[-1]
                )
            results[name + "_resolved"] = (
                results[name + "_lo"] * results[name + "_hi"] > 0
            )
        rows.extend(pd.DataFrame(results).iloc[1:-1].to_dict("records"))
    assert len(rows) == 33
    write("volume", rows)


def root(m, s, a, x):
    def drive(t):
        return max(v[0] for v in ps.states(s, a, m(s, a, x, t), t).values())

    t = brentq(drive, 450, 1550)
    assert drive(t - 0.1) > 0 > drive(t + 0.1)
    return t


def cp_screen():
    pure = pd.read_csv(MATH / "overlap36/inputs/janaf.csv").set_index("salt")
    scans = pd.read_csv(INPUT / "scans135.csv")
    series = pd.read_csv(INPUT / "cp135.csv")
    anl = pd.read_csv(MATH / "coordination_response/inputs/anl2020.csv")
    events, stats, runs = [], [], []
    for salt, (s, a, names, x0, x1) in S.items():
        tab = scans[scans.salt == salt]
        floor = tab.end_C.max() + 273.15
        sets = {"nominal": np.array(x0), "assay": np.array(x1)}
        for label, x in sets.items():
            for model, m in ps.controls().items():
                t = root(m, s, a, x)
                floor = max(floor, t)
                events.append(
                    dict(
                        salt=salt,
                        composition=label,
                        model=model,
                        last_K=t,
                        onset_K=tab.onset_C.mean() + 273.15,
                        end_K=tab.end_C.mean() + 273.15,
                        span_K=tab.span_K.mean(),
                        min_span=tab.span_K.min(),
                        max_span=tab.span_K.max(),
                    )
                )
        data = series[series.salt == salt]
        t0 = data.T_C.to_numpy()
        y0 = data.filter(regex=r"^run").dropna(axis=1).to_numpy()
        assert np.all(np.diff(t0) > 0)
        groups = []
        for buffer in (0, 10, 20):
            mask = t0 + 273.15 > floor + buffer
            groups.append(
                ("135", buffer, t0[mask], y0[mask], data.sd_sheet.to_numpy()[mask])
            )
        if salt == "FLiNaK":
            ts = anl.T_C.to_numpy()
            groups.extend(
                [
                    (
                        "135_matched",
                        None,
                        ts,
                        np.array([np.interp(ts, t0, y) for y in y0.T]).T,
                        None,
                    ),
                    ("ANL", None, ts, anl[["S2", "S3"]].to_numpy(), None),
                ]
            )
        for source, buffer, t, y, sheet in groups:
            assert len(t) > 1 and min(t) >= t0[0] and max(t) <= t0[-1]

            def avg(z):
                return trapezoid(z, t, axis=0) / np.ptp(t)

            common = dict(
                salt=salt,
                source=source,
                buffer=buffer,
                n=len(t),
                low_C=t[0],
                high_C=t[-1],
            )
            for j, v in enumerate(avg(y)):
                runs.append(dict(**common, run=j + 1, Cp_JgK=v))
            for label, x in sets.items():
                if label == "assay" and source == "ANL":
                    continue
                mass = x @ np.array([M[i] for i in names])
                refs = {
                    "Tm": pure.loc[names, "Cpl"].values,
                    "1300": pure.loc[names, "Cp1300"].values,
                }
                if salt == "FLiNaK":
                    refs["legacy"] = np.array([64.183, 72.989, 71.965])
                for model, m in ps.controls().items():
                    states = [m.state(s, a, x, T + 273.15) for T in t]
                    exc = np.array([z.cp for z in states])
                    sec = (states[-1].enthalpy - states[0].enthalpy) / np.ptp(t)
                    assert abs(sec - avg(exc)) < 0.02
                    for ref, cp in refs.items():
                        yh = (x @ cp + exc) / mass
                        e = yh - y.mean(1)
                        assert min(yh) > 0
                        stats.append(
                            dict(
                                **common,
                                composition=label,
                                model=model,
                                ref=ref,
                                obs=avg(y).mean(),
                                pred=(x @ cp + sec) / mass,
                                excess_JmolK=sec,
                                RMS=np.sqrt(np.mean(e**2)),
                                peak=max(abs(e)),
                                sd_mean=y.std(1).mean(),
                                within=int(sum(abs(e) <= y.std(1))),
                                within_sheet=int(sum(abs(e) <= sheet))
                                if sheet is not None
                                else None,
                            )
                        )
    write("events", events)
    write("cp", stats)
    write("runs", runs)
    solid = pd.read_csv(INPUT / "solid.csv")
    h = trapezoid(solid.Cp_JmolK, solid.T_K)
    write(
        "solid",
        [
            dict(
                model=k,
                T_last_K=root(m, "LKC", "Cl", np.array([0.575, 0.165, 0.26])),
                dH303_470_Jmol=h,
            )
            for k, m in ps.controls().items()
        ],
    )


if __name__ == "__main__":
    volume()
    cp_screen()
