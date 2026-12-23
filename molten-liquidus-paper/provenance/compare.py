"""Derive the liquidus deviation tables from the recorded model temperatures."""

from pathlib import Path
import numpy as np
import pandas as pd
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from openpyxl import load_workbook

root = Path(__file__).resolve().parent
folder = root.parent / "molten-cage/results"
t = pd.read_csv(folder / "readings.csv", index_col="id")
s = pd.read_csv(
    root.parent / "molten-liquidus-paper/results/motion_temperatures.csv",
    index_col="id",
)
assert t.index.equals(s.index)
np.testing.assert_allclose(t[["observed", "x"]], s[["observed", "x"]])
t["SEAM"] = s.SEAM
t["study"] = t.study.replace(
    {"Deadmore": "Deadmore and Machin", "Samuseva": "Samuseva and Plyushchev"}
)
systems = {
    "LK-Cl": "LiCl–KCl",
    "LK-F": "LiF–KF",
    "NC-Cl": "NaCl–CsCl",
    "NR-F": "NaF–RbF",
    "NC-F": "NaF–CsF",
}
names = {
    "candidate": "Latest",
    "SP": "Sangster–Pelton",
    "FTsalt": "FTsalt",
    "local": "Published diagram",
    "SEAM": "Manuscript SEAM",
    "variance": "Variance",
    "threshold": "Threshold",
}
audit = root.parent / "molten-liquidus-paper/results"
decisions = pd.read_csv(audit / "order_decisions.csv", index_col="id")
assert t.index.equals(decisions.index) and t.working.equals(decisions.source_choice)
t["ordered"] = decisions.ordered
panels = {
    "Ordered": "ordered",
    "Source choice": "working",
    "Full A": "included_in_article",
    "Full B": "included_with_SP_diagram",
}
assert t.index.is_unique and t[list(panels.values())].sum().tolist() == [
    56,
    60,
    104,
    104,
]
assert t.loc[t.ordered, list(panels.values())].all().all()
scores = pd.read_csv(folder / "scores.csv")
rows = []
studies = []


def stats(d, col):
    e = d[col] - d.observed
    assert e.notna().all()
    i = e.abs().idxmax()
    return {
        "N": len(e),
        "RMSE (K)": np.sqrt((e**2).mean()),
        "Worst (K)": abs(e[i]),
        "Below 10 K": (e.abs() < 10).sum(),
        "Worst ID": i,
        "Study at maximum": d.at[i, "study"],
        "x at maximum": d.at[i, "x"],
        "Measured (K)": d.at[i, "observed"],
        "Calculated (K)": d.at[i, col],
        "Signed error (K)": e[i],
        "Mean error (K)": e.mean(),
    }


for (panel, flag), ref in zip(
    panels.items(), [None, "working", "primary", "alternate"]
):
    d = t[t[flag]]
    for k, label in [("five", "All five"), *systems.items()]:
        u = d if k == "five" else d[d.system == k]
        for col, name in names.items():
            if col == "local":
                if k == "five":
                    continue
                name = u.diagram.iloc[0]
            row = stats(u, col)
            rows.append({"Series": panel, "Melt": label, "Calculation": name, **row})
            if k != "five":
                for st, g in u.groupby("study"):
                    studies.append(
                        {
                            "Series": panel,
                            "Melt": label,
                            "Calculation": name,
                            "Study": st,
                            **stats(g, col),
                        }
                    )
            if (
                ref is not None
                and k in ["five", "NC-F"]
                and col in ["candidate", "SP", "FTsalt", "local"]
            ):
                key = {"candidate": "two_modes", "local": "Dixon"}.get(col, col)
                r = scores[
                    (scores.name == key) & (scores.group == ref) & (scores.scope == k)
                ].iloc[0]
                np.testing.assert_allclose(
                    [row["RMSE (K)"], row["Worst (K)"], row["Below 10 K"]],
                    [r.rms, r.worst, r.below10],
                    rtol=0,
                    atol=1e-8,
                )
                assert row["Worst ID"] == r.worst_id
r = pd.DataFrame(rows)
st = pd.DataFrame(studies)
detail = t[
    [
        "system",
        "study",
        "x",
        "observed",
        "width",
        "ordered",
        "working",
        "included_in_article",
        "included_with_SP_diagram",
        "diagram",
    ]
].copy()
detail.system = detail.system.map(systems)
detail.columns = [
    "Melt",
    "Study",
    "x",
    "Measured (K)",
    "Reported ±K",
    "Ordered",
    "Source choice",
    "Full A",
    "Full B",
    "Diagram",
]
for col, name in names.items():
    detail[name + " (K)"] = t[col]
    detail[name + " error (K)"] = t[col] - t.observed
detail = detail.rename_axis("ID").reset_index()
notes = [
    (
        "Scope",
        "All five binary melts. Each temperature has equal weight within its selection.",
    ),
    (
        "Ordered",
        "56 readings. Both readings in each unresolved NaF–RbF pair are reserved. See Order decisions.",
    ),
    (
        "Source choice",
        "60 observations. Basin for LiCl–KCl, Lipkina for NaF–CsF, all readings in the other three melts.",
    ),
    (
        "Full A",
        "104 observations. Deadmore and Machin digitized from Lipkina Figure 6.",
    ),
    (
        "Full B",
        "104 observations. The same ten points read from Sangster and Pelton Figure 7 replace those in Full A.",
    ),
    (
        "Counting",
        "The 114 rows are a union. Never add the panels together or count both versions of Deadmore.",
    ),
    (
        "Latest",
        "NaF–CsF uses the PBE0/def2-SVPD ring ratio (grid 2). Four other melts use the variance formulation.",
    ),
    (
        "Internal models",
        "Manuscript SEAM, Variance and Threshold are earlier project calculations.",
    ),
    (
        "Published comparisons",
        "Sangster–Pelton equations, FTsalt diagrams and one published diagram per melt.",
    ),
    (
        "Other diagrams",
        "Sridar for LiCl–KCl, Glazoff for LiF–KF, Alders for NaCl–CsCl, Yin for NaF–RbF, Dixon for NaF–CsF.",
    ),
    (
        "RMSE (K)",
        "Square root of the mean of squared temperature errors. All five pools individual readings.",
    ),
    (
        "Worst (K)",
        "Largest absolute temperature error. The signed error is calculated minus measured.",
    ),
    (
        "Below 10 K",
        "Strict absolute error below 10 K. This target is separate from measurement uncertainty.",
    ),
    (
        "x",
        "Mole fraction of the first salt. The uncertainty column is blank where no width was available.",
    ),
    (
        "Scope of evidence",
        "Model choices were informed by the reported temperatures. The results are retrospective.",
    ),
    (
        "Run records",
        "240 trials and controls in the latest study. Nine failed stability checks and have no scores.",
    ),
    (
        "Reproduction",
        "Run compare.py alongside molten-cage and molten-liquidus-paper in their parent workspace.",
    ),
]
tabs = {
    "Latest": r[r.Calculation == "Latest"],
    "Published and latest": r[
        ~r.Calculation.isin(["Variance", "Threshold", "Manuscript SEAM"])
    ],
    "All calculations": r,
    "By study": st,
    "Temperatures": detail,
    "Guide": pd.DataFrame(notes, columns=["Item", "Description"]),
    "Run scores": scores,
    "Order decisions": decisions.reset_index(),
    "Order pairs": pd.read_csv(audit / "order_pairs.csv"),
    "Selections": pd.read_csv(audit / "order_comparisons.csv"),
    "Maximum sets": pd.read_csv(audit / "order_ranges.csv"),
    "Paired differences": pd.read_csv(audit / "order_paired.csv"),
    "Run checks": pd.read_csv(folder / "stability.csv"),
}
for k, f in list(tabs.items())[:5]:
    f.to_csv(root / (k.lower().replace(" ", "_") + ".csv"), index=False)
file = root / "liquidus-errors.xlsx"
with pd.ExcelWriter(file, engine="openpyxl") as writer:
    for key, frame in tabs.items():
        frame.to_excel(writer, index=False, sheet_name=key)
        sh = writer.sheets[key]
        sh.auto_filter.ref = sh.dimensions
        sh.freeze_panes = "C2" if key != "Guide" else "B2"
        sh.sheet_view.showGridLines = False
        sh.sheet_view.zoomScale = 85
        sh.row_dimensions[1].height = 30
        for j, col in enumerate(frame.columns, 1):
            width = max(
                len(col) + 4,
                14
                if frame[col].dtype.kind in "fiu"
                else max(frame[col].astype(str).map(len)) + 3,
            )
            sh.column_dimensions[get_column_letter(j)].width = min(
                width, 42 if key != "Guide" else 112
            )
        for i, row in enumerate(sh.iter_rows(), 1):
            if key == "Guide" and i > 1:
                sh.row_dimensions[i].height = 33
            for cell in row:
                title = i == 1
                cell.fill = PatternFill(
                    "solid",
                    fgColor="163650"
                    if title
                    else (
                        "DDF0EA"
                        if row[1].value == "All five"
                        else ("F1F6F9" if i % 2 == 0 else "FFFFFF")
                    ),
                )
                cell.font = Font(
                    name="Calibri",
                    size=11,
                    color="FFFFFF" if title else "15344D",
                    bold=title or row[1].value == "All five",
                )
                cell.alignment = Alignment(vertical="center", wrap_text=key == "Guide")
                if isinstance(cell.value, float):
                    cell.number_format = (
                        "0.000000"
                        if key
                        in [
                            "Run checks",
                            "Run scores",
                            "Order pairs",
                            "Order decisions",
                        ]
                        or frame.columns[cell.column - 1].startswith("x")
                        else "0.00"
                    )
        sh.sheet_properties.pageSetUpPr.fitToPage = True
        sh.page_setup.orientation = "landscape"
        sh.page_setup.fitToWidth = 1
        sh.page_setup.fitToHeight = 0
        sh.print_title_rows = "1:1"
wb = load_workbook(file, read_only=True)
assert all(wb[k].max_row == len(f) + 1 for k, f in tabs.items())
print({k: len(f) for k, f in tabs.items()})
print(r[(r.Calculation == "Latest") & (r.Melt == "All five")].to_string(index=False))
