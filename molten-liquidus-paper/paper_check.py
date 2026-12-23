"""Check the article tables, references and the fixed-composition bath calculation."""

from pathlib import Path
import re
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
lit = root / "literature"
for name in ["order_decisions.csv", "dft_readings.csv"]:
    pd.testing.assert_frame_equal(
        pd.read_csv(root / "results" / name),
        pd.read_csv(lit / name),
        rtol=1e-10,
        atol=1e-10,
    )
keys = ["panel", "system", "model"]
stats = pd.read_csv(lit / "comparison.csv").set_index(keys)
assert len(stats) == 87 and stats.index.is_unique
dft = "DFT-informed"
main = [
    ("LK-Cl", dft),
    ("LK-Cl", "Basin 2008"),
    ("LK-Cl", "Sridar"),
    ("LK-F", dft),
    ("LK-F", "Glazoff"),
    ("NC-Cl", dft),
    ("NC-Cl", "Alders"),
    ("NC-F", dft),
    ("NC-F", "Lipkina 2022"),
    ("NC-F", "Dixon"),
    ("NC-F", "JRCMSD as plotted in Lipkina 2022"),
    ("NR-F", dft),
    ("NR-F", "Yin"),
]
perturbation = [(salt, "Davydov and Tkachev 2021") for salt in ("LK-F", "NC-F")]
perturbation += [
    (salt, "Davydov and Elterman 2024 " + treatment + " EoS")
    for salt in ("NC-F", "NC-Cl")
    for treatment in ("without", "with")
]
for file, expected in [
    ("engineering.tex", main),
    ("engineering_support.tex", perturbation),
]:
    rows = []
    for line in (root / file).read_text().splitlines():
        cols = [v.strip() for v in line.split(r"\\")[0].split("&")]
        if len(cols) == 4 and cols[2].replace(".", "").isdigit():
            rows.append(cols[2:])
    for row, (system, model) in zip(rows, expected, strict=True):
        precision = (
            0
            if expected is perturbation
            else (2 if model in [dft, "Basin 2008"] else 1)
        )
        numbers = [
            stats.at[(panel, system, model), metric]
            for panel in ("ordered",)
            for metric in ("RMSE_K", "worst_K")
        ]
        assert row == [f"{v:.{precision}f}" for v in numbers], (row, numbers)

sens = pd.read_csv(lit / "sensitivity.csv").set_index(keys)
for pair in perturbation:
    row = sens.loc[("ordered", *pair)]
    assert abs(row.RMSE_K - row.pchip_RMSE) < 1
row = sens.loc[("ordered", "NC-F", "Lipkina 2022")]
assert [round(v, 1) for v in [row.minus2px_lower_RMSE, row.plus2px_upper_RMSE]] == [
    10.6,
    11.8,
]
points = pd.read_csv(lit / "temperatures.csv", dtype={"id": str})
assert len(points) == 1616
p = points[(points.panel == "ordered") & (points.system == "NC-F")].set_index(
    ["id", "model"]
)
for key, x, T in [("55", 58.79, 1141.21)]:
    assert round(100 * p.at[(key, "SP"), "x"], 2) == x
    assert round(p.at[(key, "SP"), "T_K"], 2) == T
assert round(p.at[("55", "Lipkina 2022"), "calculated_K"], 2) == 1121.43
case = pd.read_csv(root / "results/phase_example.csv").set_index(["model", "T_K"])
for model, values in [(dft, [0.05164, 0.02779, 0.00207, 0]), ("SP", [0] * 4)]:
    rows = case.loc[model].loc[[1125, 1130, 1135, 1140]]
    np.testing.assert_allclose(rows.solid_mol_fraction, values, rtol=0, atol=5e-6)
    np.testing.assert_allclose(
        rows.T_liquidus_K, p.at[("55", model), "calculated_K"], rtol=0, atol=1e-6
    )
    assert (rows.CsF_drive_at_z_Jmol < 0).all()

article = re.sub(
    r"\\input\{(electronic|dft_methods|comparison|engineering|response|thermal)\}",
    lambda m: (root / (m[1] + ".tex")).read_text(),
    (root / "manuscript.tex").read_text(),
)
cited = list(
    dict.fromkeys(
        k
        for group in re.findall(r"\\cite\{([^}]+)\}", article)
        for k in group.split(",")
    )
)
refs = re.findall(r"\\bibitem\{([^}]+)\}", (root / "literature.tex").read_text())
assert cited == refs and len(refs) == 42, (cited, refs)

from calculator import historical as liquid

# Check S13 through S15 against the calculations, including the conservative
# rounding used for estimates of the minimum thermodynamic factor and heats.
tables = re.findall(
    r"\\begin\{tabular\}.*?\\midrule(.*?)\\bottomrule",
    (root / "molecular_support.tex").read_text(),
    re.S,
)
assert len(tables) == 3


def numeric(t, n):
    return np.array(
        [
            [float(x) for x in row.split("&")[-n:]]
            for row in tables[t].split(r"\\")
            if "&" in row
        ]
    )


data = root / "results"
var = pd.read_csv(data / "selected_variation.csv")
selected = var[(var.source == "ordered") & (var.tol != 20)]
np.testing.assert_array_equal(
    numeric(0, 4), selected.minimum_variation.round(3).to_numpy().reshape(4, 4)
)
assoc = pd.read_csv(data / "association_limits.csv")
ref = assoc[assoc.eutectic == "reference"]
entries = []
for system, source in [
    ("NR-F", "selected"),
    ("NC-F", "selected"),
]:
    cases = ref[(ref.system == system) & (ref.source == source)].sort_values("dx")
    entries.append(cases.excluded_through.tolist())
np.testing.assert_array_equal(numeric(1, 2), entries)
omitted = ref[ref.source.str.startswith("omit_")].set_index("source")
assert len(omitted) == 26
assert omitted.loc[["omit_O6", "omit_446", "omit_57"], "excluded_through"].tolist() == [
    3,
    13,
    2,
]
for system, op, target in [("NC-F", min, 0.01312933), ("NR-F", max, -0.00155784)]:
    p = liquid.LIQUIDS[system]
    c, t = p["x_e"], p["T_e"]
    a, b = [np.exp(-liquid.fusion(s, t) / (liquid.R * t)) for s in p["salts"]]
    edge = 1 - 2 * c + op(c * a, a * a) + op(-(1 - c) * b, -b * b)
    assert abs(edge - target) < 1e-8, (system, edge)
st = pd.read_csv(data / "molecular_stability.csv")
np.testing.assert_array_equal(
    numeric(2, 6),
    np.column_stack(
        [
            st.lower_T,
            np.floor(1000 * st.factor) / 1000,
            np.floor(st.heat_A / 10) / 100,
            np.floor(st.heat_B / 10) / 100,
            st.bends_A,
            st.bends_B,
        ]
    ),
)
print(
    "Verified Tables 5 and S12–S15, the phase example, association limits, source consistency and 42 references in citation order."
)

# Check the chapter structure and the revised SI against the article inputs.
model_text = article.split(r"\section{Molecular thermodynamic model}")[1].split(
    r"\section{Computational methods}"
)[0]
assert re.findall(r"\\subsection\{(.*?)\}", model_text) == ["SEAM", "DFT-SEAM"]
assert r"\subsection{Density functional theory calculations}" in article
temps = pd.read_csv(data / "paper_temperatures.csv", dtype={"id": str})
assert set(temps.id) == set(points.loc[points.panel == "ordered", "id"])
assert len(temps) == 56 and temps["DFT-SEAM_error_K"].abs().max().round(2) == 9.96
assert len(temps[temps.system == "NC-F"]) == 12
assert (temps[temps.system == "NC-F"].study == "Lipkina").all()


def table_values(file, nrow, ncols):
    body = re.findall(
        r"\\begin\{tabular\}.*?\\midrule(.*?)\\bottomrule",
        (root / file).read_text(),
        re.S,
    )[nrow]
    return np.array(
        [
            [float(v) for v in line.split("&")[-ncols:]]
            for line in body.split(r"\\")
            if "&" in line
        ]
    )


active = pd.read_csv(data / "selected_intervals.csv").set_index("id").loc[["O6", "55"]]
q = active.lo
np.testing.assert_array_equal(
    table_values("supporting.tex", 0, 4),
    np.column_stack(
        [
            active.y.round(5),
            q.round(5),
            (100 * np.expm1(q)).round(2),
            (liquid.R * q).round(3),
        ]
    ),
)
np.testing.assert_array_equal(
    table_values("supporting.tex", 1, 2),
    np.column_stack([[8, 6, 9, 3], selected[selected.tol == 10].margin.round(5)]),
)
factors = pd.read_csv(data / "selected_factors.csv")
a = factors.loc[
    (factors.left == "e") | (factors.left == "O6"), ["x1", "x2", "lower", "SP", "upper"]
].clip(lower=0)
np.testing.assert_array_equal(
    table_values("extensions.tex", 0, 5),
    a.round({"x1": 5, "x2": 5, "lower": 3, "SP": 3, "upper": 3}),
)
np.testing.assert_array_equal(
    [
        round(v, 2)
        for col in ("FT_min", "FT_max")
        for v in (np.sqrt(np.mean(temps[col] ** 2)), temps[col].max())
    ],
    [7.06, 27.89, 17.49, 41.85],
)
for i, systems in enumerate([["LK-Cl", "LK-F", "NC-Cl"], ["NC-F", "NR-F"]]):
    part = pd.concat([temps[temps.system == k].sort_values("x") for k in systems])
    expected = part[["x", "observed", "DFT-SEAM", "SEAM", "DFT-SEAM_error_K"]].round(2)
    expected["x"] = part.x.round(5)
    np.testing.assert_array_equal(table_values("order_support.tex", i, 5), expected)
print(
    "Verified both model subsections, DFT methods, Tables S1, S2, S7, S10 and S11 and the FTsalt reading ranges."
)

# Reconcile Table 1 against each transcription, counting the duplicate series once.
decisions = pd.read_csv(data / "order_decisions.csv", dtype={"id": str})
selection = article.split(r"\label{selection}", 1)[1].split(r"\end{tabular}", 1)[0]
counts = {}
for line in selection.splitlines():
    cells = [v.strip() for v in line.split("&")]
    if len(cells) == 5 and cells[1].isdigit():
        counts[cells[0]] = tuple(map(int, cells[1:3]))
assert len(counts) == 6
for flag in ["included_in_article", "included_with_SP_diagram"]:
    records = decisions[decisions[flag]]
    retained = records[records.ordered]
    assert counts["Total"] == (len(records), len(retained)) == (104, 56)
    assert set(retained.id) == set(temps.id)
    for k, subset in records.groupby("system"):
        melt = "--".join(liquid.LIQUIDS[k]["salts"])
        assert counts[melt] == (len(subset), subset.ordered.sum())
    assert retained.groupby(["system", "study"]).size().to_dict() == {
        ("LK-Cl", "Basin"): 14,
        ("LK-F", "Aukrust"): 10,
        ("NC-Cl", "Murgulescu and Sternberg"): 6,
        ("NC-F", "Lipkina"): 12,
        ("NR-F", "Holm"): 8,
        ("NR-F", "ORNL"): 6,
    }
print("Verified Table 1 against both source transcriptions and all 56 retained IDs.")

for study, target in [
    ("Holm", [[3.13, 6.42, 8.84], [-3.28, 4.79, 10.49]]),
    ("ORNL", [[-2.58, 7.11, 9.96], [-10.84, 18.39, 35.85]]),
]:
    subset = pd.read_csv(data / "paper_temperatures.csv").query(
        'study == @study and system=="NR-F"'
    )
    for model, row in zip(["DFT-SEAM", "SP"], target):
        e = subset[model] - subset.observed
        np.testing.assert_array_equal(
            np.round([e.mean(), np.sqrt(np.mean(e**2)), abs(e).max()], 2), row
        )
eut = pd.read_csv(data / "eutectic_effect.csv")
np.testing.assert_array_equal(
    eut[["first_min", "first_max", "second_max"]].round(3),
    [[2.281, 3.317, 0.723], [0.482, 0.756, 0.724]],
)
heat = pd.read_csv(data / "thermal_effect.csv")
np.testing.assert_array_equal(heat.rms.round(2), [1.37, 0.88, 0.88])
np.testing.assert_array_equal((heat.heat / 1000).round(2), [16.58, 16.07, 15.32])
np.testing.assert_array_equal(heat.peak.round(), [929, 959, 989])
sites = pd.read_csv(data / "sharing_effect.csv")
np.testing.assert_array_equal(
    sites[["rms", "worst"]].round(2),
    [[2.04, 3.78], [6.53, 10.22], [5.63, 8.51], [6.81, 9.96]],
)
for test in (heat, sites):
    assert test.Gamma.min() > 0.199 and test[["heat_A", "heat_B"]].min().min() > 1390
    assert test.min_cp.min() > 60
print(
    "Verified eutectic comparison, heating estimates, shared-site effects and source-specific errors."
)
