"""Evaluate fixed equations with one transcription per source. Keep the full ledger."""

import numpy as np
import pandas as pd
from analysis import D, OUT, LIQUIDS, l
from provenance.lif_kf import phase

a = pd.read_csv(
    OUT / "states.csv", dtype={"id": str}, float_precision="round_trip"
).set_index("id")
trans = pd.read_csv(D / "inputs/predictions.csv", dtype={"id": str})
alt = a.source.eq("SP_ref49")
assert set(a[alt].index) == set(map(str, range(74, 84)))
main = a[~alt].copy()
main.to_csv(OUT / "primary_states.csv")
for key, frame in [("primary", main), ("alternative", a[a.source != "Deadmore"])]:
    frame[["system", "source", "x", "observed", "width"]].to_csv(
        OUT / (key + "_observations.csv")
    )
    assert len(frame) == 91 and frame.index.is_unique
# Verify all ten LiF–KF points using original pixel positions and axis interpolation.
x, t = phase(2)
lk = main.query("system=='LK-F'")
np.testing.assert_allclose(x, lk.x, rtol=0, atol=1e-12)
np.testing.assert_allclose(t, lk.observed, rtol=0, atol=1e-10)
tags = (
    pd.read_csv(D / "provenance/markers.csv")
    .query("series=='L6' and event in ['upper','square']")
    .copy()
)
gr = pd.read_csv(D / "provenance/graph.csv").set_index("series").loc["L6"]
nc = main.query("system=='NC-F'")
np.testing.assert_allclose(
    1 - (tags.px - gr.x0) / (gr.x1 - gr.x0), nc.x, rtol=0, atol=1e-12
)
np.testing.assert_allclose(
    gr.high - (tags.py - gr.y0) * (gr.high - gr.low) / (gr.y1 - gr.y0),
    nc.observed,
    rtol=0,
    atol=1e-10,
)
assert list(nc.source) == list(
    tags.event.map({"upper": "Lipkina", "square": "Deadmore"})
)
tags["id"] = nc.index
tags.to_csv(OUT / "figure6_markers.csv", index=False)

extra = trans.query("panel=='extra' and name=='frozen'").set_index("id")
ledger = pd.concat([a, extra])[["system", "source", "x", "observed", "width"]].copy()
ledger["archive_role"] = np.where(
    ledger.index.isin(main.index),
    "primary",
    np.where(ledger.index.isin(extra.index), "additional", "alternative transcription"),
)
ledger["study"] = ledger.source.replace(
    {
        "SP_ref49": "Deadmore",
        "ORNL_open": "ORNL",
        "ORNL_filled": "ORNL",
        "legacy_LK": "Aukrust",
        "SP_ref33": "Aukrust",
        "SP_ref24": "Holm",
        "SP_ref88": "Murgulescu and Sternberg",
    }
)
ledger["crystal"] = [
    LIQUIDS[r.system]["salts"][int(r.x < LIQUIDS[r.system]["x_e"])]
    if abs(r.x - LIQUIDS[r.system]["x_e"]) > 1.0e-12
    else "eutectic"
    for r in ledger.itertuples()
]
assert len(ledger) == 114 and ledger.index.is_unique
# A crystal inferred from the model eutectic need not be the reported solid.
events = {
    "Basin": "tabulated liquidus",
    "Lipkina": "upper DSC circle in Lipkina Fig. 6",
    "Deadmore": "historical upper square in Lipkina Fig. 6",
    "SP_ref49": "historical liquidus symbol in SP Fig. 7",
    "ORNL_open": "open upper symbol in ORNL Fig. 3.6, method unresolved",
    "ORNL_filled": "filled upper symbol in ORNL Fig. 3.6, method unresolved",
    "SP_ref24": "liquidus symbol in SP Fig. 6",
    "legacy_LK": "upper symbol in SP Fig. 2",
    "Samuseva": "upper symbol in Dixon Fig. 3b",
    "SP_ref33": "upper symbol in SP Fig. 12",
    "SP_ref88": "upper symbol in SP Fig. 12 or 17",
}
ledger["source_event"] = ledger.source.map(events)
ledger.loc[ledger.source.eq("SP_ref88"), "source_event"] = ledger.system.map(
    {"LK-Cl": "upper symbol in SP Fig. 12", "NC-Cl": "upper symbol in SP Fig. 17"}
)
ledger["reported_crystal"] = "not tabulated here"
for i in range(1, 15):
    ledger.loc["B" + str(i), "reported_crystal"] = "LiCl" if i <= 6 else "KCl"
ledger["assignment"] = "liquidus from diagram"
ledger.loc[ledger.source.eq("Basin"), "assignment"] = "reported liquidus"
ledger["notes"] = ""
ledger.loc["B7", "notes"] = (
    "Separate eutectic arrest at 625.15 K excluded. Model eutectic at x=0.580."
)
ledger.loc[["S08", "S11"], "notes"] = (
    "Overlapping symbols. Graphical assignment uncertain."
)
ledger.loc[ledger.source.isin(["Deadmore", "SP_ref49"]), "notes"] = (
    "Same study. Cooling curves per SP, visual polythermal per Dixon."
)
assert ledger.source_event.notna().all()
# Preserve the earlier role column only for reproducing historical calculations.
ledger["included_in_article"] = ledger.source.ne("SP_ref49")
ledger["included_with_SP_diagram"] = ledger.source.ne("Deadmore")
assert ledger.included_in_article.sum()==ledger.included_with_SP_diagram.sum()==104
ledger.to_csv(OUT / "ledger.csv")
medians = (
    pd.read_csv(D / "provenance/markers.csv")
    .query("series=='L6' and event in ['lower','base_square']")
    .copy()
)
medians["temperature"] = gr.high - (medians.py - gr.y0) * (gr.high - gr.low) / (
    gr.y1 - gr.y0
)
medians.groupby("event").temperature.agg(["size", "median", "min", "max"]).to_csv(
    OUT / "lower_events.csv"
)


def summarize(e):
    return dict(
        n=len(e),
        rms=np.sqrt(np.mean(e**2)),
        worst=abs(e).max(),
        bias=e.mean(),
        hits=sum(abs(e) < 10),
        over=sum(abs(e) > 20),
        median=np.median(abs(e)),
        sse=sum(e**2),
    )


rows = []
for name, b in [
    ("primary", main),
    ("original", a),
    ("alternative", a[a.source != "Deadmore"]),
]:
    for sys, g in [("all", b), *b.groupby("system")]:
        for law in ["SP", "anchored", "strain", "T", "two"]:
            rows.append(
                dict(panel=name, group=sys, name=law, **summarize(g[law] - g.observed))
            )
        for law in ["FTsalt", "Dixon", "Yin", "Sridar"]:
            ref = trans[trans.name.eq(law) & trans.id.isin(g.index)].set_index("id")
            if len(ref) != len(g):
                continue
            ref = ref.loc[g.index]
            np.testing.assert_allclose(ref.x, g.x, atol=1e-9, rtol=0)
            np.testing.assert_allclose(ref.observed, g.observed, atol=1e-5, rtol=0)
            row = dict(
                panel=name,
                group=sys,
                name=law,
                **summarize(ref.prediction - g.observed),
            )
            if law == "FTsalt":
                # Independent two-pixel displacements, on each reading's archived envelope.
                for tag, errors in [
                    (
                        "min",
                        np.maximum(
                            0, np.maximum(ref.lo2 - g.observed, g.observed - ref.hi2)
                        ),
                    ),
                    (
                        "max",
                        np.maximum(
                            abs(ref.lo2 - g.observed), abs(ref.hi2 - g.observed)
                        ),
                    ),
                ]:
                    row["rms_" + tag] = np.mean(errors**2) ** 0.5
                    row["worst_" + tag] = errors.max()
            rows.append(row)
for law in ["frozen", "Dixon", "FTsalt", "SP"]:
    b = trans[trans.name.eq(law) & trans.id.isin(set(extra.index) | set(nc.index))]
    assert len(b) == 35 and b.id.is_unique
    b = b.set_index("id")
    np.testing.assert_allclose(
        b.observed, ledger.loc[b.index, "observed"], atol=1e-5, rtol=0
    )
    if law == "frozen":
        b["prediction"] = [l.liquidus("NC-F", x) for x in ledger.loc[b.index, "x"]]
    rows.append(
        dict(
            panel="expanded",
            group="NC-F",
            name="T" if law == "frozen" else law,
            **summarize(b.prediction - ledger.loc[b.index, "observed"]),
        )
    )
scores = pd.DataFrame(rows)
scores.to_csv(OUT / "panel_scores.csv", index=False)
print(
    scores.query("panel=='primary' and group in ['NC-F','all']")
    .round(5)
    .to_string(index=False)
)
bias = a.loc[a.system == "NC-F", ["source", "T", "observed"]].join(ledger.crystal)
bias["error"] = bias["T"] - bias.observed
bias.groupby(["source", "crystal"]).error.agg(["size", "mean"]).to_csv(
    OUT / "branch_bias.csv"
)
errors = []
for r in main.itertuples():
    c = LIQUIDS[r.system]["x_e"]
    xs = [r.x - 0.002, r.x + 0.002] + ([c] if abs(r.x - c) <= 0.002 else [])
    errors.append(max(abs(l.liquidus(r.system, x) - r.observed) for x in xs))
print(
    "Primary shift RMS, worst, hits",
    np.mean(np.square(errors)) ** 0.5,
    max(errors),
    sum(np.array(errors) < 10),
)
pd.DataFrame({"id": main.index, "max_abs_error": errors}).to_csv(
    OUT / "primary_shift.csv", index=False
)
for z in [a, main]:
    gain = (z.strain - z.observed) ** 2 - (z["T"] - z.observed) ** 2
    print(
        "SSE reduction shares",
        len(z),
        gain[z.system.isin(["NC-F", "NR-F"])].sum() / gain.sum(),
        gain[gain.index.isin(["O6", "68", "79"])].sum() / gain.sum(),
    )
print("Common x prediction", l.liquidus("NC-F", 0.4))

rows = []
for dx, errors_at_dx in [
    (0, abs(main["T"] - main.observed)),
    (0.002, np.array(errors)),
]:
    rows.append(
        dict(
            dx=dx,
            rms=np.mean(errors_at_dx**2) ** 0.5,
            worst=max(errors_at_dx),
            hits=sum(errors_at_dx < 10),
        )
    )
pd.DataFrame(rows).to_csv(OUT / "shifts.csv", index=False)
