"""Retrospective sensitivity of fixed-equation comparisons to sparse systems."""

from pathlib import Path

import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
records = pd.read_csv(here.parents[1] / "research-plan/records.csv")
events = pd.read_csv(here.parent / "cycle1/results/event_map.csv")
d = records.merge(
    events[["id", "event_class", "family_hint"]], on="id", validate="one_to_one"
)
d["system"] = d.cations + "-" + d.anion
d["order"] = d.cations.str.len()
multi = d[d.order > 2]
counts = multi.system.value_counts()
panels = {
    "full": d,
    "binary": d[d.order == 2],
    "ternary": d[d.order == 3],
    "quaternary": d[d.order == 4],
    "higher": multi,
    "higher_no_singletons": multi[multi.system.map(counts) >= 2],
    "higher_min3": multi[multi.system.map(counts) >= 3],
    "higher_min5": multi[multi.system.map(counts) >= 5],
    "higher_plot_only": multi[multi.event_class == "plot_ternary"],
    "higher_no_Barton": multi[multi.family_hint != "Barton"],
    "tabulated_unstarred": d[
        d.event_class.isin(["table_heat", "table_cool", "table_dsc"])
    ],
}
rows = []
for name, x in panels.items():
    for model in ["study38", "SP"]:
        e = x[model + "_error_K"].abs()
        width = x.width_K
        rows.append(
            dict(
                panel=name,
                model=model,
                n=len(x),
                systems=x.system.nunique(),
                rms_K=np.sqrt((e**2).mean()),
                equal_system_K=np.sqrt((e**2).groupby(x.system).mean().mean()),
                peak_K=e.max(),
                peak_id=x.loc[e.idxmax(), "id"],
                passes=(e < 10).sum(),
                above40=(e > 40).sum(),
                widths=width.count(),
                inside=(e <= width).sum(),
            )
        )
out = pd.DataFrame(rows)
archive = pd.read_csv(here.parent / "cycle12/results/scores.csv")
for row in out[out.panel.isin(["full", "binary", "ternary", "higher"])].itertuples():
    orig = archive[(archive.model == row.model) & (archive.panel == row.panel)].iloc[0]
    np.testing.assert_allclose(
        [row.n, row.rms_K, row.peak_K, row.passes],
        [orig.n, orig.rms_K, orig.peak_K, orig.below10],
        atol=1e-8,
    )
out.to_csv(here / "panels.csv", index=False, float_format="%.6f")
delta = multi.SP_error_K**2 - multi.study38_error_K**2
groups = pd.DataFrame(
    dict(
        n=counts,
        squared_error_reduction_pct=100
        * delta.groupby(multi.system).sum()
        / delta.sum(),
    )
)
groups.sort_values("squared_error_reduction_pct", ascending=False).to_csv(
    here / "influence.csv", float_format="%.4f"
)
print(out.to_string(index=False))
