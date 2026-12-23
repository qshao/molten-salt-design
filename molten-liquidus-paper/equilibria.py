"""Liquidus comparisons at all distinct reported compositions and temperatures."""

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from analysis import D, OUT, LIQUIDS, R
from calculator import liquid as l
from bounds import minimum
from proof_audit import realization


def sp(key, x):
    """First saturation on cooling, using the original SP activities for both salts."""
    p = LIQUIDS[key]
    v = l.Jet(x, 1)
    h, s = (l.poly(p[name], v) for name in ["H", "S"])

    def drive(t):
        g = h - t * s
        return max(
            l.fusion(salt, t) + g.v + (1 - i - x) * g.d + R * t * np.log(y)
            for i, (salt, y) in enumerate(zip(p["salts"], (x, 1 - x)))
        )

    return brentq(drive, p["T_min"], 1300.0)


def compare():
    ledger = pd.read_csv(
        OUT / "ledger.csv", dtype={"id": str}, float_precision="round_trip"
    )
    # Count Deadmore and Machin once. Both transcriptions remain in the ledger.
    d = (
        ledger.loc[ledger.source != "SP_ref49"]
        .drop(columns="archive_role")
        .set_index("id")
    )
    p = pd.read_csv(D / "inputs/predictions.csv", dtype={"id": str})
    assert len(d) == 104 and d.index.is_unique
    for model in ["SP", "FTsalt"]:
        chart = p[p.name == model].set_index("id").loc[d.index]
        np.testing.assert_allclose(chart.observed, d.observed, rtol=0, atol=1e-5)
        np.testing.assert_allclose(chart.x, d.x, rtol=0, atol=1e-9)
        d[model] = chart.prediction
    assert chart[["lo2", "hi2"]].notna().all().all()
    direct = [sp(k, x) for k, x in zip(d.system, d.x)]
    np.testing.assert_allclose(direct, d.SP, atol=1e-5, rtol=0)
    d["SP"] = direct
    d["SEAM"] = [l.liquidus(k, x) for k, x in zip(d.system, d.x)]

    def shifted(k, x, t):
        c = LIQUIDS[k]["x_e"]
        xs = [x - 0.002, x + 0.002]
        if xs[0] <= c <= xs[1]:
            xs.append(c)
        return max(abs(l.liquidus(k, u) - t) for u in xs)

    d["composition_limit"] = [
        shifted(r.system, r.x, r.observed) for r in d.itertuples()
    ]
    d["FT_min"] = np.maximum(
        0, np.maximum(chart.lo2 - d.observed, d.observed - chart.hi2)
    )
    d["FT_max"] = np.maximum(abs(chart.lo2 - d.observed), abs(chart.hi2 - d.observed))
    d.to_csv(OUT / "liquidus.csv")
    summary = []
    for key, frame in [*d.groupby("system", sort=False), ("all", d)]:
        for name in [
            "SP",
            "FTsalt",
            "SEAM",
            "composition_limit",
        ]:
            e = (
                frame[name]
                if name == "composition_limit"
                else frame[name] - frame.observed
            )
            r = dict(
                group=key,
                name=name,
                n=len(frame),
                rms=np.sqrt(np.mean(e**2)),
                worst=abs(e).max(),
                below10=sum(abs(e) < 10),
                median=np.median(abs(e)),
            )
            if name == "FTsalt":
                for suffix in ["min", "max"]:
                    bound = frame["FT_" + suffix]
                    r["rms_" + suffix] = np.sqrt(np.mean(bound**2))
                    r["worst_" + suffix] = max(bound)
            summary.append(r)
    out = pd.DataFrame(summary)
    out.to_csv(OUT / "liquidus_summary.csv", index=False)
    print(out.round(4).to_string(index=False))
    charts = []
    for model in ["Sridar", "Glazoff", "Alders", "Dixon", "Yin"]:
        points = p[p.name == model].set_index("id")
        mixture = points.system.unique().item()
        for chart, excluded in [("Lipkina", "SP_ref49"), ("SP", "Deadmore")]:
            rows = points[points.source != excluded]
            expected = ledger[
                (ledger.system == mixture) & (ledger.source != excluded)
            ].set_index("id")
            assert set(rows.index) == set(expected.index)
            err = rows.prediction - expected.observed
            charts.append(
                dict(
                    diagram=chart,
                    system=mixture,
                    source=model,
                    n=len(err),
                    rms=np.sqrt(np.mean(err**2)),
                    worst=abs(err).max(),
                )
            )
    pd.DataFrame(charts).to_csv(OUT / "published_diagrams.csv", index=False)
    return d.reset_index()


def activities(d):
    summary, values = [], []
    for k in ("NR-F", "NC-F"):
        frame = d[d.system == k].copy()
        for tol in (28.40, 30.0, 35.0):
            for i in (0, 1):
                result, records = realization(k, frame, tol, i, k, strain=False)
                _, nodes = minimum(k, i, frame, tol, strain=False)
                intervals = {r["id"]: r for r in nodes}
                for row in records:
                    point = intervals[row["id"]]
                    row.update(
                        tol=tol,
                        lo=point["lo"],
                        hi=point["hi"],
                        partial_entropy=-R * row["q_i"],
                    )
                summary.append(dict(**result, variation=2 * R * result["M"]))
                values.extend(records)
    pd.DataFrame(summary).to_csv(OUT / "activity_summary.csv", index=False)
    pd.DataFrame(values).to_csv(OUT / "activity_at_saturation.csv", index=False)


def historical_diagrams():
    """Check both complete transcriptions, without moving individual readings."""
    from stability import capacity
    from itertools import combinations

    source = pd.read_csv(
        OUT / "ledger.csv", dtype={"id": str}, float_precision="round_trip"
    )
    rows = []
    for chart, skip in [("Lipkina", "SP_ref49"), ("SP", "Deadmore")]:
        d = source[(source.source != skip) & (source.system == "NC-F")]
        assert len(d) == 35

        def margin(t):
            all_pairs = []
            for branch in [0, 1]:
                integral, _, _ = capacity("NC-F", branch, False)
                M, nodes = minimum("NC-F", branch, d, t, strain=False)
                assert M is not None
                for a, b in combinations(nodes, 2):
                    all_pairs.append(
                        (integral(a["y"], b["y"]) - a["lo"] + b["hi"], a["id"], b["id"])
                    )
            return min(all_pairs)

        lim = brentq(lambda t: margin(t)[0], 20, 40, xtol=1e-11)
        _, left, right = margin(lim)
        for t in [28.40, 30, 35]:
            if margin(t)[0] <= 0:
                continue
            for j in [0, 1]:
                result, points = realization("NC-F", d, t, j, chart, strain=False)
                rows.append(
                    dict(
                        diagram=chart,
                        limit=lim,
                        left=left,
                        right=right,
                        variation=2 * R * result["M"],
                        **result,
                    )
                )
    df = pd.DataFrame(rows)
    print(df[["diagram", "limit", "left", "right", "salt", "tol", "variation"]])
    df.to_csv(OUT / "transcriptions.csv", index=False)


def relative_activity(key, x, t):
    """Eq. 9a for component A at a common T, including the strain enthalpy."""
    p = LIQUIDS[key]
    v = l.Jet(x, 1)
    h, s = l.terms(key, x)
    dh = h - l.poly(p["H"], v)
    ds = s - l.poly(p["S"], v)
    return (dh.v + (1 - x) * dh.d) / (R * t), -(ds.v + (1 - x) * ds.d) / R


def profile():
    from bounds import window

    rows = []
    for key, p in LIQUIDS.items():
        for x in np.unique(np.r_[np.linspace(0.001, 0.999, 999), p["x_e"]]):
            t = l.liquidus(key, x)
            state = l.state(key, x, t)
            drive = state["liquid_minus_solid_J_mol"]
            assert abs(max(drive)) < 1e-6 and state["Gamma"] > 0
            h, s = relative_activity(key, x, t)
            if key in ("NR-F", "NC-F") and x >= p["x_e"]:
                assert abs(h + s - window(key, 0, x, t, False)) < 1e-9
            rows.append(
                dict(
                    system=key,
                    x=x,
                    T=t,
                    q=h + s,
                    enthalpy_part=h,
                    entropy_part=s,
                    Gamma=state["Gamma"],
                )
            )
    pd.DataFrame(rows).to_csv(OUT / "seam_profiles.csv", index=False)


if __name__ == "__main__":
    activities(compare())
    historical_diagrams()
    profile()
