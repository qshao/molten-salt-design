"""Numerical regression checks for the article and its supporting information."""

from analysis import D, OUT, R, LIQUIDS, l, solve
import numpy as np
import pandas as pd


def read(name, source=OUT):
    return pd.read_csv(source / (name + ".csv"), dtype={"id": str})


def close(x, y, digits=2):
    np.testing.assert_allclose(x, y, atol=0.5 * 10 ** (-digits), rtol=0)


a = read("states").set_index("id")
assert len(a) == 101 and a.index.is_unique and a.system.nunique() == 5
assert a.width.count() == 14 and (abs(a["T"] - a.observed) <= a.width).sum() == 8
b = a.loc[a.width.notna()]
close(np.mean((b["T"] - b.observed) ** 2) ** 0.5, 1.95)
for key, p in LIQUIDS.items():
    close(l.state(key, p["x_e"], p["T_e"])["liquid_minus_solid_J_mol"], 0, 5)
    for prop in ["H", "S"]:
        close(sum(p[prop]), 0, 10)
s = read("archive_steps").query("system=='all'")
close(
    s[["rms", "worst", "hits", "over"]],
    [
        [12.23, 37.13, 65, 10],
        [11.16, 37.13, 75, 9],
        [11.19, 35.53, 74, 8],
        [9.38, 23.62, 82, 6],
        [9.26, 23.48, 83, 6],
    ],
)
sse = (a.strain - a.observed) ** 2 - (a["T"] - a.observed) ** 2
close(sse[a.system.isin(["NR-F", "NC-F"])].sum() / sse.sum(), 0.93)
close(read("archive_shifts").iloc[-1][["rms", "worst", "hits"]], [10.22, 25.10, 72])
ar = read("areas")
assert ar.closure.abs().max() < 1e-10
close(ar.query("salt=='NaF'").area, [0.12341, 0.11188], 5)
low = read("lower").query("salt=='NaF'").set_index(["system", "tol"])
for k, t, v in [
    ("NR-F", 10, 0.09608),
    ("NR-F", 23.48, 0.04583),
    ("NC-F", 23.48, 0.04837),
]:
    close(low.loc[(k, t), "lower"], v, 5)
o = a.loc["O6"]
close(
    [o.observed, o.strain, o["T"], o.delta, o.linear],
    [991.87, 956.34, 985.40, 29.06, 28.41],
)
close(R * o["T"] * o.partial, 894, 0)
close(read("constraints").iloc[0].mean_delta, 1.37)
om = read("omissions").set_index(["system", "removed"])
for k, n, v in [
    ("NR-F", "no ORNL", 0),
    ("NR-F", "no O6", 0.04488),
    ("NC-F", "Lipkina", 0.02506),
    ("NC-F", "no Deadmore or replot", 0.01687),
]:
    close(om.loc[(k, n), "lower"], v, 5)
t = read("threshold")
close(t.threshold, [27.36, 26.99, 26.06, 25.84, 24.12, 24.11, 25.98, 25.00])
close(
    t[["lo1", "hi2", "lo3"]].iloc[:2],
    [[0.01417, -0.01732, 0.01687], [0.03163, 0.00713, 0.04242]],
    5,
)
close(t.lo1[0] - t.hi2[0] + t.lo3[0], low.loc[("NC-F", 23.48), "lower"], 10)
close(a.loc[["57", "68", "55"], "partial"], [0.01445, -0.05391, 0.02599], 5)
close(
    read("enthalpy").critical.iloc[[0, 1, 2, 3, 5, 6]],
    [589.6, 489.9, 132.1, 602.1, 108.2, 387.1],
    1,
)
d = D / "inputs"
r = read("range", d)
assert min(r.low) > 0 and min(r.min_heat) > 0
j = read("joint_stress", d).query("system=='NC-F'")
assert len(j) == 81 and j.unstable.sum() == 9
c = read("caloric", d).query("method=='partition 0.0'")
assert c.groupby(["system", c["T"].round(-1)]).inside.sum().tolist() == [0, 8, 5, 0]
pred = read("predictions", d)
for panel, name, expected in [
    ("main", "FTsalt", [11.82, 34.87, 65]),
    ("main", "Yin", [10.14, 31.26, 14]),
    ("main", "Dixon", [15.86, 34.13, 13]),
    ("extra", "frozen", [26.82, 45, 2]),
    ("extra", "FTsalt", [23.47, 36.68, 2]),
    ("extra", "Dixon", [23.25, 38.40, 2]),
]:
    z = pred[(pred.panel == panel) & (pred.name == name)]
    e = abs(z.prediction - z.observed)
    close([np.mean(e**2) ** 0.5, e.max(), sum(e < 10)], expected)
    if name == "frozen":
        for row in z.itertuples():
            close(l.liquidus(row.system, row.x), row.prediction, 4)
abstract = (
    (D / "manuscript.tex")
    .read_text()
    .split("section{Abstract}")[1]
    .split(r"\noindent")[0]
)
assert len(abstract.split()) <= 150

# Values for the stable constructions are never used in the molecular model ranking.
paths = read("attainment")
close(paths["M"], [0.048370, 0.045830, 0.096078, 0.096889, 0.025060], 6)
close(paths["reversals"], [3, 1, 1, 1, 2], 0)
close(paths["rms"], [15.780, 8.344, 7.310, 7.220, 14.464], 3)
assert (paths.min_gamma_bound > [0.516, 0.748, 0.610, 0.592, 0.516]).all()
close(2 * R * paths.M[:2], [0.804, 0.762], 3)
assert paths.worst.iloc[3] < 10
close(read("series").bias[:5], [-10.75, 10.42, 7.94, -1.13, 1.70])
close(read("series").changes, [1, 2, 1, 3, 3, 2])
ext = read("turns")
close(
    ext.groupby("m").increment.agg(lambda z: sum(abs(z)) * 0.5), [0.09899, 0.12341], 5
)
assert ext.groupby("m").size().eq(8).all()
close(o.change / o["T"], 0.0195, 4)
close(o.partial * R, 0.907, 3)
close(l.liquidus("NR-F", 0.27), 972.60)
close((a.observed["57"] - a.observed["69"]) / 2, 23.62)
close((a.x["57"] - a.x["69"]) * 1865, 1, 8)
extra = pred.query("id=='S07' and name=='frozen'").observed.iloc[0]
close((extra - a.observed["68"]) / 2, 28.31)
# Verify the revised tables against their unrounded source data.
ledger = read("ledger").set_index("id")
assert ledger.archive_role.value_counts().to_dict() == {
    "primary": 91,
    "alternative transcription": 10,
    "additional": 13,
}
assert ledger.index.is_unique and ledger.width.count() == 14
primary = read("primary_states").set_index("id")
assert set(primary.index) == set(ledger.query("archive_role=='primary'").index)
assert not primary.source.eq("SP_ref49").any()
assert not read("alternative_observations").source.eq("Deadmore").any()
assert not set(read("attained_temperatures").id) & set(
    a.query("source=='SP_ref49'").index
)
assert not set(read("witness").id) & set(a.query("source=='SP_ref49'").index)
panel = read("panel_scores").set_index(["panel", "group", "name"]).sort_index()
for name, expected in {
    "SP": [12.41, 37.13, 59, 10],
    "anchored": [11.24, 37.13, 69, 9],
    "strain": [11.01, 35.53, 69, 7],
    "T": [9.13, 23.48, 76, 6],
    "two": [9.26, 23.62, 76, 6],
    "FTsalt": [11.77, 34.87, 61, 10],
}.items():
    close(
        panel.loc[("primary", "all", name), ["rms", "worst", "hits", "over"]], expected
    )
for key, expected in {
    "LK-Cl": [7.46, 23.09, 31],
    "LK-F": [6.08, 9.51, 10],
    "NC-Cl": [4.83, 7.19, 6],
    "NC-F": [14.01, 23.48, 11],
    "NR-F": [6.75, 9.77, 18],
}.items():
    close(panel.loc[("primary", key, "T"), ["rms", "worst", "hits"]], expected)
close(
    panel.loc[("alternative", "all", "T"), ["rms", "worst", "hits"]], [8.37, 23.41, 80]
)
close(
    panel.loc[
        ("primary", "all", "FTsalt"), ["rms_min", "rms_max", "worst_min", "worst_max"]
    ],
    [7.06, 18.10, 27.89, 41.85],
)
for law, expected in {
    "T": [19.76, 45.00],
    "Dixon": [19.65, 38.40],
    "FTsalt": [19.79, 36.68],
}.items():
    close(panel.loc[("expanded", "NC-F", law), ["rms", "worst"]], expected)
gain = sse.loc[primary.index]
close(100 * gain.loc[["O6", "68"]].sum() / gain.sum(), 54.70)
close(100 * sse.loc[["O6", "68", "79"]].sum() / sse.sum(), 60.05)
close(100 * gain[primary.system.isin(["NC-F", "NR-F"])].sum() / gain.sum(), 92.1, 1)
close(om.loc[("NR-F", "no O6"), "max0"], 23.01)
close(read("branch_bias")["mean"], [8.50, 10.90, -6.03, -12.33, 6.97, 8.19])
close(l.liquidus("NC-F", 0.4), 1013.555, 3)
close(
    [a.loc["57", "observed"] - 24, a.loc["69", "observed"] + 24],
    [1013.135, 1013.900],
    3,
)
e = read("primary_shift").max_abs_error
close([np.mean(e**2) ** 0.5, e.max(), sum(e < 10)], [10.09, 25.10, 67])
z = read("sensitivity")
assert (
    (z.lower_Gamma > 0).all()
    and (z.heat_lower_bound > 0).all()
    and (z.maximum <= z.tolerance + 1e-8).all()
)
hc = z.query("correction=='enthalpy' and common").iloc[0]
close(hc.rms, 15.952, 3)
assert hc.max_abs_dh_A < 142 and hc.max_abs_dh_B < 1204 and hc.lower_Gamma > 0.466
h = z.query("correction=='enthalpy' and n==22 and not common").iloc[0]
assert h.TV_entropy == 0 and h.max_abs_dh_A < 157 and h.max_abs_dh_B < 1396
assert h.lower_Gamma > 0.443 and h.heat_lower_bound > 15250
close(h.rms, 15.801, 3)
u = z.query("correction=='entropy' and shift==0")
close(
    u.TV_entropy,
    [
        0.7621,
        0.7295,
        0.6668,
        0.6039,
        0.5410,
        0.8043,
        0.7169,
        0.5486,
        0.3802,
        0.2117,
        0.7275,
        0.5592,
        0.3909,
        0.2224,
    ],
    4,
)
assert (
    list(u.reversals) == [1] * 5 + [3] * 9
    and (z[z["shift"] == -4].reversals == 2).all()
)
# The 24 K calculations use the same 22 readings, assigning 57 and 69 to x=0.400.
assert (
    ledger.loc["B7", "reported_crystal"] == "KCl"
    and ledger.loc["B7", "crystal"] == "eutectic"
)
assert ledger.loc["B7", "observed"] == 630.15 and ledger.source_event.notna().all()
close(read("lower_events")["median"], [880.07, 892.36])
close(read("series24").M, [0.01526, 0.02192, 0.00157, 0.04375], 5)
close(read("series24").reversals, [1, 2, 1, 3], 0)
w = read("limits24").set_index("id")
close(w.loc[["57", "68", "55"], "q"], [0.01292, -0.01557, 0.01526], 5)
close(w.loc[["57", "68", "55"], "entropy"], [-0.107, 0.129, -0.127], 3)

close(solve("NC-F", 0.4, entropy=False)["T"], 1009.60)
close(solve("NC-F", 0.4)["partial"], 0.01445, 5)
cases = read("alternatives")
close(cases.rms, [15.96, 12.51, 15.76])
close(cases.worst, [23.97, 24, 23.48])
assert (cases.max_other < 0).all() and (cases.min_heat > 16640).all()
assert (cases.gamma_bound > [0.488, 0.407, 0.516]).all()
close(cases.M, [0.036300, 0.019621, 0.047661], 6)
assert cases.turns.tolist() == [1, 1, 3]
for scenario in cases["case"]:
    sample = read(scenario).set_index("id")
    assert len(sample) == 22 and sample.index.is_unique
    close(sample.original_temperature, a.loc[sample.index, "observed"], 9)
    close(sample.original_x, a.loc[sample.index, "x"], 9)
    close(sample.loc[["57", "69"], "x"], 0.4, 9)
    close(sample["T"] - sample.scenario_temperature, sample.error, 9)
    change = sample.scenario_temperature - sample.original_temperature
    if scenario == "shifted":
        close(change, np.where(a.loc[sample.index, "source"] == "Lipkina", -5, 5), 9)
    elif scenario == "recentered":
        assert set(change.index[change.abs() > 1e-9]) == {"57", "69"}
        close(
            (sample.scenario_temperature["57"] - sample.scenario_temperature["69"]) / 2,
            23.28,
        )
    else:
        close(change, 0, 9)
offsets = read("source_effects")
close(offsets.M, [0.043750, 0.021925, 0.019621], 6)
assert offsets.turns.tolist() == [3, 2, 1]
profiles = read("source_profiles")
for r in offsets.itertuples():
    curve = profiles[profiles["case"] == r.case]
    close(sum(abs(np.diff(curve.entropy))), r.variation, 10)
for name, frame in read("profiles24").groupby("system"):
    close(R * sum(abs(np.diff(frame.q))), 0.7275 if name == "NC-F" else 0.7295, 4)
cal = read("caloric_limits").iloc[[0, 2]]
close(cal.activity_sufficient, [589.64, 534.21])
close(cal.general_sufficient, [48.87, 44.55])
close(cal.enthalpy_lower_bound, [156.82, 141.76])
close(cal.witness_max_abs_dh_A, cal.enthalpy_lower_bound, 8)
ang = read("angular").set_index("id").loc[["O5", "O6"]]
close(ang.G_at_minus10, [6.659, 6.107], 3)
close(ang.error_low, [-11.28, -15.80])
close(read("primary_shift").set_index("id").loc["O5", "max_abs_error"], 10.86)
print(
    "Passed all numerical checks, including the new entropy, enthalpy and source analyses."
)

# Eq. 8a, Table S13 and the single-observation exclusions.
stab = read("stability")
assert (stab.heat_lower_J_mol > 0).all() and (stab.reference_gamma_min > 0).all()
assert (stab.loc[~stab.case.str.startswith("expanded"), "margin"] > 0).all()
principal = stab[
    (stab.tol == 24)
    & (((stab.system == "NR-F") & (stab.case == "plotted")) | (stab.case == "common"))
]
close(principal.margin, [0.11116, 0.10554, 0.06617, 0.09437], 5)
for _, e in stab.loc[stab.case.str.startswith("expanded")].groupby("case"):
    na = e.loc[e.salt == "NaF"]
    assert (na.left == "S07").all() and (na.right == "68").all()
    assert ((na.margin > 0) == (na.tol >= 28.38)).all()
    assert (e.loc[e.salt == "CsF", "margin"] > 0).all()
    assert (na.loc[na.tol == 28.38, "adjustment"] > 0).all()
o = stab[stab.case.str.startswith("omit") & (stab.salt == "NaF")]
close(2 * R * o.M, [0.5127, 0.2538, 0.5794, 0.7275], 4)
assert o.projected_turns.tolist() == [2, 1, 3, 3]
close(
    2 * R * stab.loc[(stab.case == "no strain") & (stab.salt == "NaF"), "M"], 1.0361, 4
)
ref = read("reference_heat")
close(ref.strain, [146.90, 216.21, 237.43])
close(ref.q_without_strain, [0.03036, 0.00887, 0.04082], 5)
close(ref.without_strain.iloc[-1], 379.19)

# Archived source offsets and caloric examples.
cond = read("conditional").set_index("case")
assert (cond.gamma_bound > 0.252).all() and (cond.max_other < 0).all()
assert (cond.max_error <= 24 + 1e-8).all()
close(cond.offset.iloc[:4], [0, 3.533, 4.639, 5], 3)
assert cond.turns.tolist() == [3, 2, 1, 1, 5, 3, 1, 3]
for name, z in read("conditional_states").groupby("case"):
    assert len(z) == cond.loc[name, "n"] and z.id.is_unique
    assert (z.competing_D_over_RT < 0).all()
    close(z.original, a.loc[z.id, "observed"], 8)
    close(
        z.scenario - z.original,
        cond.loc[name, "offset"] * np.where(a.loc[z.id, "source"] == "Lipkina", -1, 1),
        8,
    )
    close(z["T"] - z.scenario, z.error, 8)
    assert max(abs(z.error)) <= 24 + 1e-8
for case, maximum in zip(["heat_S12", "heat_3", "heat_5"], [1203.37, 427.28, 228.36]):
    profile = read("partial_heat_profiles").query("case==@case")
    close(profile.NaF.abs().max(), 141.76)
    close(profile.CsF.abs().max(), maximum)
    assert profile.NaF.iloc[-1] == 0
score = read("expanded_scores")
close(score.rms, [16.54, 14.01, 23.89, 26.82, 19.59, 19.76, 11.01, 9.13, 13.32, 12.76])
close(score.worst, [28.90, 23.48, 42.01, 45, 42.01, 45, 35.53, 23.48, 42.01, 45])
assert score.n.tolist() == [22, 22, 13, 13, 35, 35, 91, 91, 104, 104]
assert score.low_id.iloc[-1] == "S07" and score.low_id.iloc[7] == "57"
assert score.high_id.iloc[7] == "69" and score.below10.iloc[-1] == 78
close(score.low.iloc[7], -23.41)
print("Verified stability, omissions, partial enthalpies and expanded comparison.")

# Eq. 8a and the archived proof examples. These interpolations are not molecular model predictions.
realized = read("proof_summary")
assert list(realized.n) == [12, 6, 17, 5, 27, 8]
assert (realized.worst <= realized.tol + 1e-8).all()
assert (realized.heat_min > 0).all() and (realized.max_competing < 0).all()
assert (realized.gamma_lower > [0.2547, 0.2712, 0.1498, 0.1841, 0.000738, 0.1841]).all()
close(realized.max_competing, [-0.1404, -0.4601, -0.1676, -0.2489, -0.0920, -0.2489], 4)
certified = read("proof_states")
for entry in realized.itertuples():
    subset = certified[
        (certified["case"] == entry.case) & (certified.salt == entry.salt)
    ]
    assert len(subset) == entry.n and subset.id.is_unique
    close(subset["T"] - subset.observed, subset.error, 9)
    close(subset.observed, ledger.loc[subset.id, "observed"], 9)
    assert max(abs(subset.error)) <= entry.tol + 1e-8
    assert (subset.other_D_over_RT < 0).all()
print(
    "Verified each branch of the continuous construction in the archived proof examples."
)


# Molecular interpretation and the maximum-error decomposition.
def check_mechanisms():
    for key, p in LIQUIDS.items():
        c = p["x_e"]
        h, s = l.reference(p, l.Jet(c, 1))
        g0 = 1 + c * (1 - c) * (h.h / p["T_e"] - s.h) / R
        ratio = l.state(key, c, p["T_e"])["Gamma"] / g0
        if key == "NR-F":
            close(ratio, 3.30)
        if key == "LK-Cl":
            close(ratio, 0.41)
        for x in np.linspace(0.01, 0.99, 99):
            v = l.Jet(x, 1)
            strain = l.reference(p, v)[0] - l.poly(p["H"], v)
            y, w, sign = (x, c, 1) if x >= c else (1 - x, 1 - c, -1)
            predicted = p["strain"] * (1 - y) ** 2 * (y - w) * (3 * y - w)
            close(strain.v + sign * (1 - y) * strain.d, predicted, 8)
            assert predicted >= 0

    prim = read("primary_states").set_index("id")
    for key, count in [("NC-Cl", 5), ("LK-F", 5)]:
        subset = prim.loc[prim.system == key]
        if key == "LK-F":
            subset = subset.loc[subset.x > LIQUIDS[key]["x_e"]]
            assert len(subset) == count and (subset.SP > subset.observed).all()
        else:
            assert (subset.SP < subset.observed).sum() == count
        assert (subset.strain > subset.SP).all()
    for label, errors in [("38", [-13.08, -9.51]), ("41", [5.60, 9.07])]:
        row = prim.loc[label]
        close([row.SP - row.observed, row.strain - row.observed], errors)

    rows = read("mechanism")
    assert len(rows) == 72 and not rows.duplicated(["m", "id"]).any()
    close(rows.restriction + rows.release + rows.volume, rows.q, 11)
    close(rows.f + rows.derivative_part, rows.q, 11)
    for row in rows.itertuples():
        # Differentiate the total correction independently of Jet's derivative.
        def val(x):
            return l.correction("NC-F", l.Jet(x), row.m).v

        dx = 1e-6
        slope = (val(row.x + dx) - val(row.x - dx)) / (2 * dx)
        close(val(row.x) + (1 - row.x) * slope, row.q, 8)

    three = rows.loc[rows.m == 3].set_index("id")
    two = rows.loc[rows.m == 2].set_index("id")
    assert np.isnan(three.loc["57/69", "T"])
    close(
        three.loc["68", ["f", "derivative_part"]].astype(float), [-0.00261, -0.05130], 5
    )
    close(three.loc["68", "derivative_part"] / three.loc["68", "q"], 0.95)
    close(three.loc[["68", "S07", "S03"], "shift"], [-15.93, -15.55, 8.82])
    close(two.loc[["S07", "68", "S03"], "error"], [-41.40, 16.49, 42.54])
    expanded = read("expanded_states").set_index("id")
    assert len(expanded) == 104
    for modes, data, worst in [(2, two, "S03"), (3, three, "S07")]:
        predicted = pd.Series(
            {i: l.liquidus(row.system, row.x, modes) for i, row in expanded.iterrows()}
        )
        assert (predicted - expanded.observed).abs().idxmax() == worst
        ids = expanded.index[expanded.system == "NC-F"]
        close(predicted.loc[ids], data.loc[ids, "T"], 8)
        close(
            data.loc[ids, "error"],
            predicted.loc[ids] - expanded.loc[ids, "observed"],
            8,
        )
        close(
            data.loc[ids, "shift"], predicted.loc[ids] - expanded.loc[ids, "strain"], 8
        )
    pair = expanded.loc[["S07", "68"]]
    obs, calc = pair.observed, pair["T"]
    components = [
        (obs.iloc[0] - obs.iloc[1]) / 2,
        (calc.iloc[1] - calc.iloc[0]) / 2,
        abs(calc.mean() - obs.mean()),
    ]
    close(components, [28.31, 0.54, 16.15])
    close(sum(components), (calc - obs).abs().max(), 9)
    close(abs(pair.strain.mean() - obs.mean()), 0.41)


check_mechanisms()
print("Verified strain, slope ratios, both values of m and the S07 error.")


def check_equilibria():
    import re
    import subprocess
    import sys
    import mpmath as mp
    import motion

    article = (D / "manuscript.tex").read_text()
    main = read("liquidus").set_index("id")
    ledger = read("ledger").set_index("id")
    grid = read("motion_temperatures").set_index("id")
    runs = read("motion_summary")
    assert (
        len(ledger) == 114
        and ledger.index.is_unique
        and grid.index.equals(ledger.index)
    )
    assert main.index.equals(ledger.index[ledger.source != "SP_ref49"])
    assert main.source.value_counts().loc[
        ["Lipkina", "Samuseva", "Deadmore"]
    ].tolist() == [12, 13, 10]
    assert ledger.index[ledger.included_in_article].equals(main.index)
    assert ledger.index[ledger.included_with_SP_diagram].equals(
        ledger.index[ledger.source != "Deadmore"]
    )
    assert len(main) == 104 and main.width.notna().sum() == 14
    eq = "SEAM"
    from calculator import liquid as proposed
    from equilibria import relative_activity

    for name, omit in [("Lipkina", "SP_ref49"), ("SP", "Deadmore")]:
        points = grid[grid.source != omit]
        assert len(points) == 104 and points.system.value_counts()["NC-F"] == 35
        models = runs[runs.diagram == name].set_index("name")
        assert len(models) == 79 and (models.gamma_grid < 0).sum() == 28
        assert set(models.index) == set(points.columns[4:])
        close(models.loc[eq, "equal_series_rms"], 19.02 if name == "Lipkina" else 17.35)
        close(models.loc[eq, "shift_max"], 34.67)
        assert models[models.gamma_grid > 0].all_below.max() == (
            75 if name == "Lipkina" else 78
        )
        for model, r in models.iterrows():
            e = points[model] - points.observed
            assert np.isfinite(e).all()
            close([np.sqrt(np.mean(e**2)), abs(e).max()], [r.all_rms, r.all_max], 8)
            assert (abs(e) < 10).sum() == r.all_below and abs(e).idxmax() == r.all_worst
        for model in [eq, "archived_populations"]:
            close(models.loc[model, "all_max"], 31.25 if model == eq else 45.0)
        cmd = [sys.executable, str(D / "calculator/liquid.py")]
        if name == "SP":
            cmd += ["--panel", "alternative"]
        line = subprocess.check_output(cmd, text=True).strip().splitlines()[-1]
        r = models.loc["SEAM"]
        assert (
            f"{r.all_rms:.4f} K   maximum {r.all_max:.4f} K   below 10 K {int(r.all_below)}/104"
            in line
        )

    def table(label):
        section = article.split(r"\label{" + label + "}", 1)[1].split(
            r"\end{tabular}", 1
        )[0]
        return [
            line.split("\\")[0].replace("$", "").split("&")
            for line in section.splitlines()
            if re.match(r"^[^&]+&\d", line)
        ]

    from paper_data import measurements

    sample = measurements()
    sysrows = table("systems")
    assert len(sysrows) == 6
    for k, row in zip([*LIQUIDS, "all"], sysrows):
        a = sample if k == "all" else sample[sample.system == k]
        assert int(row[1]) == len(a)
        for j, name in enumerate(["DFT-SEAM", "SP", "FTsalt"]):
            err = a[name] - a.observed
            close(
                [np.sqrt(np.mean(err**2)), abs(err).max()],
                list(map(float, row[2 + 2 * j : 4 + 2 * j])),
                1 if j == 2 else 2,
            )
    branch = read("activity_at_saturation")
    z = branch[
        (branch.tol == 30) & (branch.salt == "NaF") & (branch["case"] == "NC-F")
    ].set_index("id")
    assert len(z) == 27 and len(branch) == 3 * (18 + 35)
    assert (branch.other_D_over_RT < 0).all() and (
        abs(branch.error) <= branch.tol + 1.0e-8
    ).all()
    limits = read("transcriptions")
    close(limits.limit.unique(), [28.394362, 26.422737], 6)
    for source in ["Lipkina", "SP"]:
        close(
            limits.query('diagram==@source and salt=="NaF" and tol==30').variation.iloc[
                0
            ],
            1.137784,
            6,
        )
    assert (branch[branch.id == "S10"].lo > 0).all() and (
        branch[branch.id == "S02"].hi < 0
    ).all()
    close(
        [
            R * z.loc["S10", "lo"] * z.loc["S10", "T"],
            R * z.loc["S02", "hi"] * z.loc["S02", "T"],
        ],
        [402, -152],
        0,
    )
    full = grid.loc[main.index]
    close(main.SEAM, full.SEAM, 8)
    assert set(read("liquidus_summary").name) == {
        "SP",
        "SEAM",
        "FTsalt",
        "composition_limit",
    }
    close(read("proof_pair").infimum.iloc[0], limits.limit.iloc[0], 11)
    for entry in read("activity_summary").itertuples():
        sub = branch[
            (branch.tol == entry.tol)
            & (branch["case"] == entry.case)
            & (branch.salt == entry.salt)
        ]
        assert len(sub) == entry.n
        v = np.r_[0.0, sub.q_i, 0.0]
        close(R * sum(abs(np.diff(v))), entry.variation, 8)
    for row in grid.itertuples():
        close(proposed.liquidus(row.system, row.x), row.SEAM, 8)
        a = proposed.state(row.system, row.x, row.SEAM)
        assert abs(max(a["liquid_minus_solid_J_mol"])) < 1e-6
        assert a["Gamma"] > 0

    # Independent scalar Eq. 11 and derivatives at every NaF-CsF coordinate.
    with mp.workdps(40):
        c = mp.mpf(motion.c)
        z = 4.5 * c + mp.mpf("5.7") * (1 - c)
        N = 1 + z * (1 + (z - 1) + (z - 1) ** 2)

        def f(x):
            chi = N * (x - c) ** 2 / (c * (1 - c))
            w = mp.log((1 + 2 * chi) / (1 + chi)) / (N * c * (1 - c))
            return (
                x
                * (1 - x)
                * (
                    w
                    - 3
                    * mp.log(mp.mpf(29) / 23)
                    * (x**26 - c**26 - 26 * c**25 * (x - c))
                )
            )

        for i, r in grid[grid.system == "NC-F"].iterrows():
            x = mp.mpf(r.x)
            v = motion.candidate(l.Jet(r.x, 1.0))
            close([v.v, v.d, v.h], [float(mp.diff(f, x, j)) for j in range(3)], 9)
            close(motion.root(r.x, v, True), r[eq], 8)
    summary = read("activity_summary")
    for key, vals in [("NR-F", [0.473, 0.372, 0.054]), ("NC-F", [1.383, 1.138, 0.561])]:
        close(
            summary[(summary["case"] == key) & (summary.salt == "NaF")].variation,
            vals,
            3,
        )
    assert motion.enclose() > 0.428
    print(
        "Verified Table 3 for the 56 selected temperatures, Eq. 11 and the archived trial records."
    )


check_equilibria()
