"""Generate article graphics and tables from archived data and independently checked bounds."""

from pathlib import Path
from fractions import Fraction as F
import subprocess
import os
import re
import json
from saltbounds.properties import Family
from saltbounds.scenarios import Example, standard
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from scipy.optimize import brentq
from saltbounds.design import confirm_designs, confirm_assay
from saltbounds.data import observations, load_json, require
from saltbounds.kernels import piecewise
from saltbounds.thermo import drive, R, heat, fusion, J
from saltbounds.activities import reduced, chord, coexistence, kcl_phase_split
from saltbounds.metrics import benchmark
from saltbounds.properties import events

here = Path(__file__).resolve().parent
os.chdir(here)
base = here.parent / "history"
src = base / "research-cycles/frontiers/results/forecast"
ids, good = confirm_designs(src)
confirmed = confirm_assay(src, good)
data = observations()


def df(name):
    return pd.read_csv(src / (name + ".csv"))


def format_cell(value):
    """Use mathematical signs for signed numbers, preserving TeX range dashes."""
    return re.sub(r"(?<![\d-])([+-])(?=\d)", r"$\1$", str(value))


def write(name, rows):
    Path(name + ".tex").write_text(
        "".join(" & ".join(map(format_cell, row)) + r" \\" + "\n" for row in rows)
    )


navy = "#163653"
teal = "#007A72"
rust = "#BD4E22"
light = "#DFEBF2"
mpl.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": navy,
        "text.color": navy,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "axes.titlesize": 10,
    }
)


def save(fig, name):
    fig.savefig(name + ".pdf", metadata={"CreationDate": None, "ModDate": None})
    subprocess.run(["pdftops", "-eps", name + ".pdf", name + ".eps"], check=True)
    if name == "figure2":
        subprocess.run(
            ["pdftoppm", "-png", "-singlefile", "-scale-to", "1350", "figure2.pdf", "figure2"],
            check=True,
        )
    plt.close(fig)


rows = []
early = events()
for key, (x, t) in sorted(data.items(), key=lambda q: q[1][0]):
    r = good[ids].get(key)
    vals = (
        [float(v) for v in (r.low, r.high, r.center, r.center - t, r.radius)]
        if r
        else []
    )
    rows.append(
        [
            key,
            f"{float(x):.4f}",
            f"{float(t):.2f}",
            f"{float(early[key]):.2f}",
            *([f"{y:.3f}" for y in vals] if r else ["Retained"] + ["--"] * 4),
        ]
    )
write("observations", rows)
allsets = df("design_complete")
for row in allsets.itertuples():
    b = good[frozenset(row.train.split())]
    require(
        abs(float(max(p.radius for p in b.values())) - row.max_radius) < 1e-8, "design"
    )
write(
    "designs",
    [
        [
            f"{i + 1}",
            r.train,
            f"{r.max_radius:.4f}",
            f"{r.rms:.2f}",
            f"{r.worst:.2f}",
            r.inside,
        ]
        for i, r in allsets.iterrows()
    ],
)
controls = df("control_scores").set_index(["panel", "model"])
external = df("across_scores").set_index(["source", "model"])


def fmt(r):
    return f"{r.rms:.2f} / {r.worst:.2f}"


write(
    "controls",
    [
        [
            title,
            fmt(controls.loc["set1", key]),
            fmt(controls.loc["omit", key]),
            fmt(external.loc["all", "forecast" if key == "bounds" else key]),
        ]
        for key, title in [
            ("bounds", "Liquidus interval midpoint"),
            ("linear", "Linear interpolation"),
            ("PCHIP", "Shape-preserving cubic"),
            ("study38_resid", "Ion-size model + correction"),
            ("SP_resid", "SP + correction"),
            ("study38", "Ion-size model"),
            ("SP", "SP"),
        ]
    ],
)
write(
    "benchmark",
    [
        [
            name,
            f"{r['rms']:.2f}",
            f"{r['system_rms']:.2f}",
            f"{r['worst']:.2f}",
            r["strict"],
            r["above40"],
            r["complete"],
            r["within"],
        ]
        for name, r in zip(
            ["Study 38", "SP"], benchmark(base / "research-plan/records.csv").values()
        )
    ],
)
# All fourteen interior liquidus data, with an enlarged eutectic region.
basin = df("basin_curve").sort_values("x")
joint = df("joint_curve").sort_values("x")
e = basin.loc[basin["T"].idxmin()]
x0 = float(e.x)
fig, (a, b) = plt.subplots(
    1, 2, figsize=(6.48, 3.3), gridspec_kw={"width_ratios": [1.24, 1]}
)
measured = df("basin_interior").sort_values("x")
for ax in (a, b):
    for xx, c in [(basin.x <= x0, navy), (basin.x >= x0, teal)]:
        ax.plot(basin.x[xx], basin["T"][xx], lw=1.55, color=c)
    ax.errorbar(
        measured.x,
        measured.obs,
        yerr=2,
        fmt="o",
        mfc="white",
        mec=rust,
        color=rust,
        ms=4,
        capsize=2,
        lw=1,
        zorder=4,
    )
    ax.set(xlabel="LiCl mole fraction", ylabel="Temperature (K)")
a.set(xlim=(0, 1), ylim=(590, 1090), title="(a)   Solid–liquid equilibrium")
a.hlines(e["T"], 0, 1, colors=navy, lw=0.75, linestyles="--")
a.text(0.49, 930, "Liquid", ha="center", fontsize=10)
a.text(0.19, 760, "Liquid\n+ KCl(s)", ha="center", color=navy)
a.text(0.837, 698, "Liquid\n+ LiCl(s)", ha="center", color=teal)
a.text(0.5, 598, "KCl(s) + LiCl(s)", ha="center", fontsize=8)
b.set(
    xlim=(0.562, 0.607),
    ylim=(620, 651),
    title="(b)   Eutectic region",
    xticks=[0.57, 0.58, 0.59, 0.60],
)
b.fill_between([0.58054, 0.58308], 625.39, 628.24, color="#95C8D9", zorder=0)
b.plot(0.582, 625.15, "D", ms=4, color=rust)
b.annotate(
    "Reported eutectic",
    xy=(0.582, 625.15),
    xytext=(0.586, 621.5),
    ha="center",
    fontsize=8,
    arrowprops={"arrowstyle": "-", "lw": 0.75, "color": rust},
)
b.text(0.582, 644, "Last crystal\ndisappears", ha="center", fontsize=8)
fig.subplots_adjust(left=0.1, right=0.98, top=0.87, bottom=0.18, wspace=0.41)
save(fig, "figure1")

# Two thermodynamically consistent solutions with different mixing heats.
fig = plt.figure(figsize=(6.48, 6.98))
grid = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.66])
a, b, c, d = [fig.add_subplot(grid[i, j]) for i in range(2) for j in range(2)]
res = fig.add_subplot(grid[2, :])
partials = []
for frame, k, color, label, style in [
    (basin, 1000, navy, "Sangster–Pelton heat", "-"),
    (joint, 1, teal, "Tabulated", "--"),
]:
    common = dict(color=color, ls=style, lw=1.6, label=label)
    a.plot(frame.x, frame["T"], **common)
    b.plot(frame.x, frame.H / k, **common)
    c.plot(frame.x, frame.S, **common)
    u = frame.loc[(frame.x - 0.582).abs().idxmin()]
    require(abs(u.x - 0.582) < 1e-9, "composition")
    if frame is basin:
        h = np.array([heat(i, 0.582) for i in (0, 1)])
        ent = -float(R) * np.array([u.B, u.A])
        pts = measured
    else:
        pts = df("joint_points").sort_values("x")
        h = 1000 * np.array([u.K, u.Li])
        std = np.array([float(fusion(i, J(F(str(u["T"])))).mid) for i in (0, 1)])
        ent = (h + std) / u["T"] + float(R) * (
            np.log([0.418, 0.582]) - np.array([u.D0, u.D1])
        )
    partials.append((h, ent))
    sign = -1 if frame is basin else 1
    res.plot(
        np.arange(14) + sign * 0.125,
        pts.error,
        "o" if sign == -1 else "s",
        color=color,
        ms=4,
    )
tt = np.linspace(628.37, 1000, 80)
dh, ds = np.subtract(partials[1], partials[0])
for i, camp in enumerate(["KCl", "LiCl"]):
    d.plot(
        tt,
        dh[i] - tt * ds[i],
        color=[rust, navy][i],
        ls=["-", "--"][i],
        lw=1.6,
        label=camp,
    )
d.axhline(0, lw=0.55, color="0.55")
d.text(930, -710, "KCl", color=rust, weight="bold", fontsize=8)
d.text(925, 6, "LiCl", color=navy, weight="bold", fontsize=8)
res.set(
    title="(e)   Final melting at all fourteen compositions",
    xticks=range(14),
    xticklabels=[f"{100 * x:g}" for x in measured.x],
    xlabel="LiCl (mol%)",
    ylabel="Error (K)",
    ylim=(-2.68, 2.68),
    yticks=[-2, 0, 2],
)
res.tick_params(axis="x", labelsize=8)
res.axhspan(-2, 2, color=light, zorder=0)
res.axhline(0, color=navy, lw=0.5)

a.errorbar(
    measured.x, measured.obs, yerr=2, fmt="o", ms=4, color=rust, mfc="white", capsize=2
)
a.set(
    xlim=(0.541, 0.614),
    ylim=(620, 679),
    xlabel="LiCl mole fraction",
    ylabel="Liquidus (K)",
    title="(a)   Near the eutectic",
)
b.errorbar(
    [0.25 / 0.999, 0.595, 0.749],
    [-2.83, -3.52, -3.04],
    yerr=[0.13, 0.15, 0.05],
    fmt="o",
    ms=4,
    mfc="white",
    color=rust,
    capsize=3,
    zorder=4,
)
b.set(
    xlim=(0, 1),
    ylim=(-4.9, 0.3),
    xlabel="LiCl mole fraction",
    ylabel="Excess enthalpy (kJ/mol)",
    title="(b)   Enthalpy of mixing",
)
c.set(
    xlim=(0, 1),
    ylim=(-1.4, 0.12),
    xlabel="LiCl mole fraction",
    ylabel="Excess entropy (J mol⁻¹ K⁻¹)",
    title="(c)   Excess entropy",
)
d.set(
    xlim=(620, 1010),
    ylim=(-755, 100),
    xlabel="Temperature (K)",
    ylabel="Change in chemical potential (J/mol)",
    title="(d)   At 58.2 mol% LiCl",
)
handles = [
    plt.Line2D([], [], marker=s, ls=style, color=co, markersize=4, label=name)
    for s, style, co, name in [
        ("o", "-", navy, "Eq. (8)"),
        ("s", "--", teal, "Tabulated"),
    ]
]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False)
fig.subplots_adjust(
    left=0.114, right=0.973, top=0.948, bottom=0.120, wspace=0.48, hspace=0.74
)
save(fig, "figure3")

# Reduced partial entropies on each branch.
fig, axes = plt.subplots(1, 2, figsize=(6.48, 3.12))
for s, ax, trio in [
    (0, axes[0], ["B10", "B8", "B7"]),
    (1, axes[1], ["B5", "B4", "B3"]),
]:
    x, t = zip(*(data[i] for i in trio))
    xx = np.array(list(map(float, x)))
    yy = np.array(
        [[float(reduced(s, u, v + dt).mid) for u, v in zip(x, t)] for dt in (-2, 0, 2)]
    )
    lower, upper = chord(data, trio, s)
    require(upper < 0 if not s else lower > 0, "two-term exclusion")
    ax.fill_between(xx[[0, 2]], yy[0, [0, 2]], yy[2, [0, 2]], color=light)
    ax.plot(xx[[0, 2]], yy[1, [0, 2]], color=navy, ls="--", lw=1)
    ax.errorbar(
        xx,
        yy[1],
        yerr=[yy[1] - yy[0], yy[2] - yy[1]],
        fmt="o",
        ms=5,
        color=rust,
        capsize=4,
    )
    ax.set(
        xlabel="LiCl mole fraction",
        ylabel="Reduced partial entropy, " + ("Q₀" if not s else "Q₁"),
        xticks=xx,
        xlim=(xx[0] - 0.013, xx[-1] + 0.013),
        title=["(a)   KCl saturation", "(b)   LiCl saturation"][s],
    )
    ax.set_xticklabels([f"{i:.3f}" for i in xx])
fig.subplots_adjust(left=0.11, right=0.986, top=0.86, bottom=0.2, wspace=0.4)
save(fig, "figureS3")
activity = []
for i, (x, t) in sorted(data.items(), key=lambda r: r[1][0]):
    s = int(float(x) > x0)
    act, gamma = coexistence(s, x, t)
    entropy = [
        float((-R.numerator * reduced(s, x, t + dt) / R.denominator).mid)
        * float((s - x) ** 2)
        for dt in [2, 0, -2]
    ]
    activity.append(
        [
            f"{float(x):.4f}",
            ("KCl", "LiCl")[s],
            f"{float(act.mid):.4f}",
            f"{float(gamma.mid):.4f}",
            *[f"{q:.3f}" for q in [entropy[1], entropy[0], entropy[2]]],
        ]
    )
write("activities", activity)
fig = plt.figure(figsize=(6.46, 5.26))
grid = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0])
a, b, solid_ax = (
    fig.add_subplot(grid[0, 0]),
    fig.add_subplot(grid[0, 1]),
    fig.add_subplot(grid[1, :]),
)
case = next(
    r for r in load_json(src / "opponents.json") if r["name"] == "B11" and r["L"] == 24
)
xx = np.linspace(0.30, 0.5, 101)
temps = []
actdiff = []
for j, (w, c) in enumerate(zip(case["sides"], [teal, rust])):
    partial = piecewise(w, 24, -7)

    def root(x):
        terms = [float(partial(s, x)) for s in (0, 1)]

        def equation(t):
            return max(float(drive(s, x, F(str(t))).mid) + terms[s] for s in (0, 1))

        return brentq(equation, 600, 1100)

    y = np.array([root(F(f"{x:.5f}")) for x in xx])
    require(abs(y[50] - float(w["T"])) < 0.0001, "counterexample")
    temps.append(y)
    temp = np.unique(np.r_[np.linspace(805, 845, 81), float(w["T"])])
    phase = [100 * kcl_phase_split(partial, 0.4, t, 0.5)[0] for t in temp]
    require(
        abs(phase[list(temp).index(830)] - [0, 2.10616][j]) < 1e-4, "KCl lever rule"
    )
    solid_ax.plot(
        temp,
        phase,
        ls=["-", "--"][j],
        color=c,
        lw=1.8,
        label=["Curve 1", "Curve 2"][j],
    )
    solid_ax.plot(830, phase[list(temp).index(830)], "o", ms=4, color=c)
    ln_activity = np.array(
        [
            float(partial(0, F(f"{x:.5f}")))
            + np.log(1 - x)
            + float(heat(0, F(f"{x:.5f}")) / (R * 950))
            for x in xx
        ]
    )
    actdiff.append(ln_activity)
    a.plot(xx, y, color=c, ls=["-", "--"][j], lw=1.6, label=["Curve 1", "Curve 2"][j])
    a.plot(0.4, y[50], "o", color=c, ms=5)
a.errorbar(
    [0.3, 0.5],
    [904.15, 727.15],
    yerr=2,
    fmt="s",
    color=navy,
    ms=4,
    capsize=3,
    label="Measured",
)
a.set(
    xlim=(0.29, 0.51),
    xticks=np.arange(0.3, 0.51, 0.05),
    xlabel="LiCl mole fraction",
    ylabel="Liquidus temperature (K)",
    title="(a)   KCl liquidus",
)
a.errorbar(
    0.4,
    826.15,
    yerr=2,
    fmt="D",
    ms=4,
    color=navy,
    mfc="white",
    zorder=5,
    label="Omitted",
)
a.legend(loc="upper right", frameon=False, fontsize=7, handlelength=1.4)
b.axhline(0, color="0.5", lw=0.7)
diff = actdiff[1] - actdiff[0]
require(abs(diff[50] - 0.08235245) < 1e-6, "activity ratio")
b.plot(xx, 100 * np.expm1(diff), color=navy, lw=1.7)
b.plot(0.4, 100 * np.expm1(diff[50]), "o", color=navy, ms=5)
b.text(0.4, 9.25, f"{100 * np.expm1(diff[50]):.2f}%", ha="center", weight="bold")
b.set(
    xlabel="LiCl mole fraction",
    ylabel="KCl activity difference (%)",
    title="(b)   Activity at 950 K",
    ylim=(-1, 10.7),
    xlim=(0.29, 0.51),
    xticks=np.arange(0.3, 0.51, 0.05),
)
solid_ax.axvspan(824.15, 828.15, color=light, zorder=0)
solid_ax.axvline(830, color=navy, ls=":", lw=1, zorder=0)
solid_ax.set(
    xlim=(805, 845),
    ylim=(-0.45, 9.0),
    xlabel="Temperature (K)",
    ylabel="Crystalline KCl (mol%)",
    title="(c)   Equilibrium solid fraction at 40 mol% LiCl",
)
solid_ax.text(831, 2.1, "2.11%", color=rust, va="center", weight="bold")
solid_ax.text(826.15, 7.8, "Measured liquidus", ha="center", fontsize=8)
solid_ax.legend(loc="upper right", frameon=False, fontsize=8)
fig.subplots_adjust(
    left=0.105, right=0.98, top=0.927, bottom=0.11, wspace=0.42, hspace=0.64
)
save(fig, "figureS2")

fig, (a, b) = plt.subplots(1, 2, figsize=(6.45, 3.2))
stress = df("heat_stress").query("U==800 and B<=250")
for (n, dx), symbol, col in zip(
    [(7, 0), (8, 0), (8, 0.001)], ["o", "s", "^"], [navy, teal, rust]
):
    vals = stress[(stress.n == n) & (stress.dx == dx)]
    a.plot(
        vals.B,
        vals.radius,
        marker=symbol,
        color=col,
        label=f"{n} samples, δ = {dx:g}",
        lw=1.3,
        ms=4,
    )
a.axhline(10, color="0.45", ls="--", lw=0.9)
a.set(
    xlabel="Partial enthalpy uncertainty (J/mol)",
    ylabel="Largest error bound (K)",
    title="(a)   Liquidus uncertainty",
    ylim=(7.3, 19.8),
)
a.legend(frameon=False, fontsize=8, loc="upper left")
a.set_xticks([0, 50, 100, 150, 200, 250])
b.axhspan(-10, 10, color=light)
b.axhline(0, color="0.5", lw=0.8)
for label, mark, color in [("SP_ref33", "o", teal), ("SP_ref88", "^", rust)]:
    rows = df("across").query("source==@label")
    b.scatter(
        rows.x,
        rows.error,
        marker=mark,
        s=24,
        color=color,
        label={"SP_ref33": "Aukrust et al.", "SP_ref88": "Murgulescu & Sternberg"}[
            label
        ],
    )
b.legend(frameon=False, fontsize=8, loc="upper left", handlelength=1)
b.set(
    xlabel="LiCl mole fraction",
    ylabel="Calculated − measured (K)",
    title="(b)   Earlier liquidus data",
    ylim=(-13, 41),
    xlim=(0, 1),
)
fig.subplots_adjust(left=0.1, right=0.98, top=0.87, bottom=0.18, wspace=0.42)
save(fig, "figureS1")

bounds = pd.read_csv(here.parent / "results/properties.csv")
fig, axs = plt.subplots(1, 2, figsize=(6.48, 3.54), sharey=True)
labels = [
    "Eq. (8)",
    "Tabulated",
    "Shared references",
    "Shared, L = 24",
    "Eq. (8), ±2.3 K",
    "Shared, ±2.3 K",
    "Shared, ±2 K",
]
for j, (ax, x, title) in enumerate(
    zip(axs, [0.582, 0.725], ["(a)  58.2 mol% LiCl, 900 K", "(b)  72.5 mol% LiCl, 1070.51 K"])
):
    subset = bounds[(bounds.x == x) & ~bounds["shift"]]
    for i, (mode, L, w) in enumerate(
        [
            ("fixed", 24, 0),
            ("printed", 12, 0),
            ("shared", 12, 0),
            ("shared", 24, 0),
            ("fixed", 24, 2.3),
            ("shared", 12, 2.3),
            ("shared", 12, 2),
        ]
    ):
        row = subset[
            (subset["mode"] == mode)
            & (subset.L == L)
            & (subset.event_width.fillna(0) == w)
        ].iloc[0]
        co = navy if mode == "fixed" else (rust if mode == "printed" else teal)
        ax.plot([row.a_lo, row.a_hi], [i, i], color=co, lw=2, solid_capstyle="butt")
        ax.plot([row.a_lo, row.a_hi], [i, i], ls="none", marker="|", ms=8, color=co)
        ax.plot(
            [row.example_lo, row.example_hi], [i, i], "o", ms=4, color=co, mfc="white"
        )
        if not i:
            ax.axvspan(row.a_lo, row.a_hi, color=light, zorder=-1)
    ax.axhline(3.5, color="0.65", lw=0.6, ls=":")
    ax.set(
        yticks=range(7),
        yticklabels=labels,
        ylim=(6.5, -0.6),
        xlabel="KCl activity",
        title=title,
    )
    ax.title.set_size(9)
    ax.tick_params(labelsize=8)
fig.subplots_adjust(left=0.207, right=0.974, top=0.87, bottom=0.19, wspace=0.22)
save(fig, "figureS4")

results = here.parent / "results"
pairs = pd.read_csv(results / "pairs.csv")
measurements = pd.read_csv(results / "joint_design.csv")
thermal = pd.read_csv(results / "thermal_paths.csv")
write(
    "joint-design",
    [
        [
            r.key,
            f"{r.x:.4f}",
            f"{r.lo:.1f}",
            f"{r.hi:.1f}",
            f"{r.mid:.2f}",
            f"{r.radius:.2f}",
            f"{r.error:+.2f}",
        ]
        for r in measurements.sort_values("x").itertuples()
    ],
)
write(
    "thermal",
    [
        [
            {"variable": "Final", "fixed": "Eq. (8)", "both": "Both"}[r.name],
            r.c,
            f"{r.rms:.2f} / {r.err:.3f}",
            f"{r.earlier:.3f}",
            f"{r.aHot:.6f}",
            f"{r.latent / 1000:.2f}",
            f"{r.cp_rms:.2f} / {r.cp_max:.2f}",
        ]
        for r in thermal.itertuples()
        if r.name in ("variable", "both", "fixed")
    ],
)
decisions = pairs.query('case == "B11"').sort_values("sign")
low, high = decisions.itertuples()
require(
    low.T < 830 < high.T and 0.0194 < high.solid830 < 0.0195, "joint phase decision"
)
# The final panel uses both thermal events and identical reference shifts.
fig, (cal, resolve) = plt.subplots(
    1, 2, figsize=(6.49, 3.19), gridspec_kw={"width_ratios": [1.12, 1]}
)
contrasts = (
    pd.read_csv(results / "calibration.csv").query("mesh==200").set_index("objective")
)
for j, (key, label) in enumerate(
    [
        ("unconditioned", "Free"),
        ("Li reference", "LiCl"),
        ("K reference", "KCl"),
        ("both references", "Both"),
    ]
):
    width = contrasts.loc[key, "width"] / 1000
    cal.barh(j, width, height=0.51, color=navy if j == 0 else teal)
    cal.text(
        width + 0.025, j, f"{np.ceil(width * 1000) / 1000:.3f}", va="center", fontsize=8
    )
cal.set(
    yticks=range(4),
    yticklabels=["Neither", "LiCl", "KCl", "Both"],
    ylim=(3.55, -0.55),
    xlim=(0, 1.62),
    xticks=[0, 0.5, 1, 1.5],
    xlabel=r"Upper bound on $|H_1^{\mathrm{E}}-H_2^{\mathrm{E}}|$ (kJ/mol)",
    title="(a)  References held equal",
)
resolve.axvspan(824.15, 828.15, color=light)
resolve.axvline(830, ls=":", color=navy, lw=1.15)
for j, (r, color) in enumerate(zip([low, high], [teal, rust])):
    resolve.plot(r.T, j, "o", color=color, ms=6)
    resolve.text(
        r.T,
        j - 0.18,
        f"{r.T:.2f} K",
        color=color,
        ha="center",
        fontsize=8,
        weight="bold",
    )
resolve.text(830.6, 0.48, "830 K", fontsize=8, weight="bold")
resolve.set(
    ylim=(1.42, -0.51),
    xlim=(810, 843),
    xticks=[815, 825, 835],
    yticks=[0, 1],
    yticklabels=["Liquid", "Solid +\nliquid"],
    xlabel="Liquidus temperature (K)",
    title="(b)  Phases at 830 K",
)
fig.subplots_adjust(left=0.106, right=0.99, bottom=0.194, top=0.85, wspace=0.52)
save(fig, "figure4")

# Compare the two archived descriptions at a common liquid composition.
pairrows = []
for frame, name, scale in [
    (basin, "Eq. (8)", 1000),
    (joint, "Tabulated", 1),
]:
    row = frame.loc[(frame.x - 0.582).abs().idxmin()]
    t = row["T"]
    h = row.H / scale
    s = row.S
    if frame is basin:
        partial_heat = np.array([heat(i, 0.582) for i in [0, 1]])
        residual = np.array([row.B, row.A])
    else:
        partial_heat = 1000 * np.array([row.K, row.Li])
        std = np.array([float(fusion(i, J(F(str(t)))).mid) for i in [0, 1]])
        residual = (
            np.array([row.D0, row.D1])
            - (partial_heat + std) / (float(R) * t)
            - np.log([0.418, 0.582])
        )
    require(
        abs(-float(R) * np.dot([0.418, 0.582], residual) - s) < 1e-8,
        "partial entropy average",
    )
    require(
        abs(np.dot([0.418, 0.582], partial_heat) / 1000 - h) < 1e-8,
        "partial heat average",
    )
    acts = np.array([0.418, 0.582]) * np.exp(partial_heat / (float(R) * 900) + residual)
    require(
        abs(
            float(R) * 0.9 * np.dot([0.418, 0.582], np.log(acts / [0.418, 0.582]))
            - (h - 0.9 * s)
        )
        < 1e-8,
        "Gibbs relation",
    )
    pairrows.append(
        [
            name,
            f"{t:.2f}",
            f"{h:.3f}",
            f"{s:.3f}",
            f"{h - 0.63 * s:.3f}",
            f"{h - 0.9 * s:.3f}",
            *[f"{a:.4f}" for a in acts],
        ]
    )
write("liquids", pairrows)

examples = pd.read_csv(here.parent / "results/examples.csv")
events_table = []
names = dict(fixed="Eq. (8)", printed="Tabulated", shared="Shared", prose="Text")
for mode, L, w, sign in [
    ("fixed", 30, 2, -1),
    ("fixed", 24, 2.3, -1),
    ("printed", 12, 2.3, -1),
    ("prose", 12, 2, -1),
    ("shared", 12, 2, -1),
    ("shared", 12, 2, 1),
]:
    z = examples[
        (examples.x == 0.582)
        & (examples["mode"] == mode)
        & (examples.L == L)
        & (examples.event_width == w)
        & (examples.direction == sign)
    ].iloc[0]
    require(z.final_max < 2 and z.early_max < w, "joint event fit")
    events_table.append(
        [
            names[mode]
            if mode != "shared"
            else ("Shared I" if sign == -1 else "Shared II"),
            L,
            f"{w:.1f}",
            f"{z.te:.3f}",
            f"{z.final_rms:.2f} / {z.final_max:.2f}",
            f"{z.early_rms:.2f} / {z.early_max:.2f}",
            f"{z.H582 / 1000:.3f}",
            (
                f"{z.Kref * 1.63:+.3f}, {z.Liref * 1.77:+.3f}"
                if mode == "shared"
                else "---"
            ),
        ]
    )
write("joint-events", events_table)


def interval_string(r, name, places, scale=1):
    z = 10**places
    lo = np.floor(r[name + "_lo"] * z / scale) / z
    hi = np.ceil(r[name + "_hi"] * z / scale) / z
    return f"[{lo:.{places}f}, {hi:.{places}f}]"


thermo_rows = []
for _, r in bounds[
    (~bounds["shift"])
    & (bounds["mode"] != "free")
    & (
        bounds.event_width.isna()
        | ((bounds["mode"] == "shared") & (bounds.event_width == 2))
    )
].iterrows():
    label = names[r["mode"]]
    if r.L == 24 and label == "Shared":
        label += r", $L=24$"
    if r.event_width == 2:
        label += ", both events"
    thermo_rows.append(
        [
            label,
            f"{r.x:.3f}",
            interval_string(r, "partial_H", 3, 1000)
            if label != "Eq. (8)"
            else f"{r.partial_H_lo / 1000:.3f}",
            interval_string(r, "partial_S", 3),
            interval_string(r, "a", 5),
        ]
    )
write("property-ranges", thermo_rows)

# Summarize one observable across nested constraints. The examples give
# existence, while the outer intervals enclose the full conditional class.
summary_rows = []
for mode, label in [
    ("free", "No calorimetry"),
    ("fixed", "Eq. (8)"),
    ("printed", "Tabulated"),
    ("prose", "Text"),
    ("shared", "Shared"),
]:
    for earlier in (False, True):
        if earlier and mode == "free":
            continue
        ruler = 24 if mode == "fixed" else 12
        prefix = [label, str(ruler), "Both" if earlier else "Final"]
        if earlier and mode in ("fixed", "printed"):
            summary_rows.append([*prefix, "Excluded", "---", "---"])
            continue
        group = bounds[
            (~bounds["shift"])
            & (bounds["mode"] == mode)
            & (bounds.x == 0.582)
            & (bounds.L == (24 if mode == "fixed" else 12))
            & (bounds.event_width.fillna(0) == (2 if earlier else 0))
        ]
        require(len(group) == 1, "evidence summary")
        r = group.iloc[0]
        heat_range = (
            f"{r.H582_lo / 1000:.3f}"
            if mode == "fixed"
            else interval_string(r, "H582", 3, 1000)
        )
        summary_rows.append(
            [*prefix, "Consistent", heat_range, interval_string(r, "a", 5)]
        )
write("evidence", summary_rows)

slope = pd.read_csv(results / "slope.csv")
pairs_local = json.loads((results / "slope_pairs.json").read_text())
(rec,) = [
    r
    for r in pairs_local
    if r["mesh"] == 200 and r["local"] and r["first"] is None and r["scale"] == 1
]
fam = Family(
    "shared",
    mesh=200,
    train={k: v for k, v in data.items() if k != "B11"},
    probe=".5824",
)
require(list(map(str, fam.grid)) == rec["grid"], "slope example grid")
liquids = [Example(fam, v) for v in rec["pair"]]
main = slope[(slope.mesh == 200) & (slope.scale == 1) & (slope["first"] == "250/999")]
focus = main[main.kind == "fixed local"]
require(
    np.allclose(focus.Gamma, 2.08553) and np.ptp(focus.Gex400) < 1e-7, "local equality"
)
var = pd.read_csv(results / "variable_heat.csv")
variable = var[var["first"] == "250/999"]
cases = [variable, main[main.kind == "common heat"], focus]
write(
    "phase-pairs",
    [
        [
            str(i + 1),
            f"{z['T'].min():.2f}",
            f"{z['T'].max():.2f}",
            f"{np.ptp(z['T']):.2f}",
            f"{np.diff(z.K_partialH)[0]:.2f}",
            f"{-830 * np.diff(z.K_partialS)[0]:.2f}",
            f"{np.diff(z.K_drive_Jmol)[0]:.2f}",
            f"{z.solid_pct.max():.3f}",
        ]
        for i, z in enumerate(cases)
    ],
)
fig = plt.figure(figsize=(6.48, 5.7))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
entropy, fac, dr = (
    fig.add_subplot(gs[0, 0]),
    fig.add_subplot(gs[0, 1]),
    fig.add_subplot(gs[1, :]),
)
xx = np.linspace(0.34, 0.46, 481)
for ax in (entropy, fac):
    ax.axvline(0.4, color="#91A8B3", ls=":", lw=1)
    ax.set(
        xlim=(0.34, 0.46),
        xticks=[0.34, 0.37, 0.40, 0.43, 0.46],
        xlabel="LiCl mole fraction",
    )
for e, co, style, name in zip(liquids, [teal, rust], ["-", "--"], ["A", "B"]):
    yy = np.array([e.properties(x)[1] @ [1 - x, x] for x in xx])
    entropy.plot(xx, yy, color=co, lw=1.85, ls=style, label=name)
    gg = 1 + xx * (1 - xx) * np.interp(xx, e.grid, e.k[0] + 1000 / 830 * e.k[1])
    fac.plot(xx, gg, lw=1.85, color=co, ls=style)
    tt = np.linspace(822, 838, 121)
    yy = np.array([float(R) * t * e.drive(0.4, t)[0] for t in tt])
    dr.plot(tt, yy, color=co, lw=1.8, ls=style)
    tm = e.liquidus(0.4)
    dr.plot(tm, 0, "o", ms=5, color=co)
    dr.text(
        tm - 0.22 if name == "A" else tm + 0.22,
        -18 if name == "A" else 19,
        f"{tm:.2f} K",
        color=co,
        ha="right" if name == "A" else "left",
        va="top" if name == "A" else "bottom",
        fontsize=8,
        weight="bold",
    )
    y = float(R) * 830 * e.drive(0.4, 830)[0]
    dr.plot(830, y, "o", ms=5, color=co)
    dr.text(
        830.25,
        y + 13 if name == "B" else y - 39,
        f"{y:+.1f}",
        color=co,
        va="bottom" if name == "B" else "top",
        fontsize=8,
    )
    dr.text(822.32, yy[0] + (4 if name == "B" else -59), name, weight="bold", color=co)
entropy.plot(0.4, focus.S400.mean(), "o", ms=4, color=navy)
fac.plot(0.4, focus.Gamma.mean(), "o", ms=4, color=navy)
entropy.set(
    title="(a)  Excess entropy",
    ylabel="Excess entropy (J mol⁻¹ K⁻¹)",
    ylim=(0.19, 0.44),
)
entropy.legend(frameon=False, loc="upper left", fontsize=8)
fac.set(title="(b)  Thermodynamic factor", ylabel="Γ at 830 K", ylim=(1.53, 2.58))
dr.axhline(0, color=navy, lw=0.7, zorder=-1)
dr.axvspan(824.15, 828.15, color=light, zorder=-2)
dr.axvline(830, color=navy, lw=0.85, ls=":")
dr.text(826.15, -247, "Reported liquidus ±2 K", fontsize=7.4, ha="center")
dr.set(
    xlim=(822, 838),
    ylim=(-315, 333),
    xticks=np.arange(822, 839, 2),
    yticks=[-250, -125, 0, 125, 250],
    title="(c)  KCl saturation at 40 mol% LiCl",
    xlabel="Temperature (K)",
    ylabel="KCl driving force (J/mol)",
)
fig.subplots_adjust(
    left=0.115, right=0.967, top=0.936, bottom=0.10, wspace=0.43, hspace=0.59
)
save(fig, "figure2")

fig = plt.figure(figsize=(49 / 25.4, 59 / 25.4))
a = fig.add_axes([0.10, 0.30, 0.80, 0.46])
a.axhline(0, color=navy, lw=0.65)
a.axvspan(824.15, 828.15, color=light)
a.axvline(830, color=navy, lw=0.8, ls=":")
for e, co, ls in zip(liquids, [teal, rust], ["-", "--"]):
    a.plot(tt, [float(R) * t * e.drive(0.4, t)[0] for t in tt], color=co, lw=1.5, ls=ls)
    a.plot(830, float(R) * 830 * e.drive(0.4, 830)[0], "o", ms=4, color=co)
a.set(xlim=(823, 837), ylim=(-265, 265), yticks=[], xticks=[824, 830, 836])
a.spines["left"].set_visible(False)
a.tick_params(labelsize=7)
a.text(833.55, 158, "Liquid + KCl(s)", color=rust, weight="bold", fontsize=6.4, ha="center")
a.text(827, -175, "Liquid", color=teal, weight="bold", fontsize=6.4, ha="center")
for y, label, size in [
    (0.915, "LiCl–KCl", 10),
    (0.812, "KCl driving force, 40 mol% LiCl", 6.5),
    (0.128, "Temperature (K)", 7),
    (0.04, "Same enthalpy, different activities", 6.1),
]:
    fig.text(
        0.5,
        y,
        label,
        ha="center",
        fontsize=size,
        weight="bold" if size == 10 else "normal",
    )
save(fig, "graphical")

checks = pd.read_csv(results / "saturation.csv").set_index(["case", "liquid"])
rows = []
for key, label in [
    ("original", "Pair 3"),
    ("standards", "Shifted standards"),
    ("smooth", "Smoother curves"),
    ("offset", "Shared offset"),
]:
    lo, hi = (checks.loc[(key, branch)] for branch in ("low", "high"))
    rows.append(
        [
            label,
            f"{lo.TL:.3f}",
            f"{hi.TL:.3f}",
            f"{lo.x_sat:.6f}",
            f"{hi.x_sat:.6f}",
            f"{hi.solid_pct:.3f}",
        ]
    )
write("sensitivity", rows)
variants = {
    r["case"]: r for r in json.loads((results / "saturation_curves.json").read_text())
}
fig, axes = plt.subplots(1, 2, figsize=(6.48, 2.93), sharey=True)
for ax, key, label in zip(
    axes, ["original", "smooth"], ["(a)  Pair 3", "(b)  Smoother curves"]
):
    item = variants[key]
    require(item["grid"] == list(map(str, fam.grid)), "comparison grid")
    ax.axvline(0.4, color="#91A8B3", ls=":", lw=1)
    for v, co, ls, name in zip(item["pair"], [teal, rust], ["-", "--"], ["Lower liquidus", "Higher liquidus"]):
        ex = Example(fam, v)
        ax.plot(ex.grid, ex.k[0], color=co, ls=ls, lw=1.75, label=name)
    ax.set(
        xlabel="LiCl mole fraction",
        xlim=(0, 1),
        xticks=np.linspace(0, 1, 6),
        title=label,
    )
axes[0].set_ylabel("Curvature of −Sᴱ/R,  f″")
axes[1].legend(frameon=False, loc="lower right", fontsize=8)
fig.subplots_adjust(left=0.105, right=0.97, top=0.86, bottom=0.21, wspace=0.15)
save(fig, "figureS5")

# Matched calculations for Table 1 and the heating paths in S8.
spans = pd.read_csv(results / "transfer_bounds.csv")
fixed = pd.read_csv(results / "fixed_profile.csv")
paths = pd.read_csv(results / "heat_comparison.csv")
width_rows = []
for r in spans.itertuples():
    require(r.lo < r.a < 0 < r.b < r.hi, "matched drives")
    width_rows.append(
        [
            str(r.limit),
            {"free": "None", "shared": "Five transfers"}[r.mode],
            f"{r.a:.1f}",
            f"{r.b:.1f}",
            f"{np.floor(r.inner * 10) / 10:.1f}--{np.ceil(r.outer * 10) / 10:.1f}",
        ]
    )
write("widths", width_rows)
sensitivity = pd.read_csv(results / "transfer_sensitivity.csv", dtype={"first_x": str, "early_K": str})
arrest_rows = []
for r in sensitivity.sort_values(["limit", "early_K"], kind="stable").itertuples():
    require(0 < r.percent_low < r.percent_high < 100, "transfer effect")
    arrest_rows.append([
        r.limit,
        "Omitted" if r.early_K == "omitted" else r.early_K,
        "$250/999$" if r.first_x == "250/999" else f"{float(r.first_x):.3f}",
        f"{r.thermal_inner:.2f}--{r.thermal_outer:.2f}",
        f"{r.combined_inner:.2f}--{r.combined_outer:.2f}",
        f"{r.percent_low:.2f}--{r.percent_high:.2f}",
    ])
write("transfer-sensitivity", arrest_rows)
profile_rows = []
for kind, label in [
    ("H", "None"),
    ("HS", r"$S^{\rm E}$"),
    ("HSk", r"$S^{\rm E}$ and $(S^{\rm E})''$"),
]:
    pair = fixed[fixed.fixed == kind].sort_values("sign")
    a, b = pair.TL
    require(a < 830 < b, "opposite phase decisions")
    profile_rows.append([label, f"{a:.2f}", f"{b:.2f}", f"{b - a:.2f}"])
write("profile", profile_rows)
write(
    "heating",
    [
        [
            r"$c=7$" if r.model == "Both +7" else r.model,
            f"{r.tl:.2f}",
            f"{r.fraction * 100:.2f}",
            f"{r.first:.2f}",
            f"{r.full:.2f}",
            f"{r.total:.2f}",
        ]
        for r in paths.itertuples()
    ],
)


# Equilibrium crystallization on a one-mole feed basis. The ideal mixing
# term is common to all three descriptions. Pure liquid references cancel.


def sp_potentials(x, temperature):
    """Liquid minus pure solid potentials, Sangster and Pelton Eqs. 44–45."""
    rt = float(R) * temperature
    return np.array(
        [
            rt * (standard(i, temperature) + np.log(x if i else 1 - x))
            + heat(i, x)
            + temperature * (i - x) ** 2 * (7.627 - 4.958 * (2 * x + i - 1))
            for i in (0, 1)
        ]
    )


def crystal_path(potential, z=0.4, temperature=830.0):
    """Integrate the KCl balance and compare Gibbs energies via Euler's relation."""
    from scipy.integrate import quad

    def drive_at(fraction):
        return potential(z / (1 - fraction), temperature)[0]

    def total(fraction):
        x = z / (1 - fraction)
        dk, dl = potential(x, temperature)
        require(dl < 0, "LiCl must stay undersaturated")
        return (1 - z - fraction) * dk + z * dl

    root = brentq(lambda t: potential(z, t)[0], 810, 850)
    fs = brentq(drive_at, 0, 0.012) if drive_at(0) > 0 else 0.0
    amounts = np.unique(np.r_[np.linspace(0, 0.012, 241), fs])
    forces = np.array([drive_at(f) for f in amounts])
    energies = np.array([total(f) for f in amounts]) - total(0)
    require(np.all(np.diff(forces) < 0), "KCl driving force must decrease")
    require(amounts[energies.argmin()] == fs, "phase balance at Gibbs minimum")
    for stop in (fs, 0.012):
        integral, _ = quad(drive_at, 0, stop, epsabs=1e-10)
        require(abs(total(stop) - total(0) + integral) < 1e-8, "crystallization work")
    return amounts, forces, energies, [root, forces[0], 100 * fs, min(energies)]


def liquid_potential(model):
    return lambda x, t: float(R) * t * model.drive(x, t)


fig, axes = plt.subplots(1, 2, figsize=(6.48, 3.28))
for ax in axes:
    ax.axhline(0, color="#879AAA", lw=0.75)
    ax.set(
        xlim=(0, 1.2), xticks=np.arange(0, 1.21, 0.3), xlabel="Solid KCl (mol% of feed)"
    )
axes[0].set(
    title="(a)  KCl driving force",
    ylabel="Liquid minus solid (J/mol KCl)",
    ylim=(-200, 82),
    yticks=[-200, -150, -100, -50, 0, 50],
)
axes[1].set(
    title="(b)  Gibbs energy change",
    ylabel=r"$\Delta G_{\mathrm{feed}}$ (J/mol of feed)",
    ylim=(-0.43, 1.6),
    yticks=[-0.25, 0, 0.5, 1, 1.5],
)
for label, co, ls, potentials, expected in [
    ("A", teal, "-", liquid_potential(liquids[0]), [827.61, -64.83, 0, 0]),
    ("B", rust, "--", liquid_potential(liquids[1]), [832.40, 64.83, 0.667, -0.217]),
    ("Sangster and Pelton", navy, "-.", sp_potentials, [830.27, 6.98, 0.082, -0.003]),
]:
    amount, force, energy, stats = crystal_path(potentials)
    if label in ("A", "B"):
        model = liquids[0 if label == "A" else 1]
        gamma = 1 + 0.24 * np.interp(0.4, model.grid, model.k[0] + (1000 / 900) * model.k[1])
        require(abs(gamma - 2.022516) < 5e-7, "Composition fluctuations at 900 K")
        require(abs(0.24 / gamma - 0.118664) < 5e-7, "Neutral salt variance")

    require(
        np.all(np.abs(np.subtract(stats, expected)) < [0.005, 0.005, 0.0005, 0.0005]),
        "Figure 5 " + label,
    )
    for ax, values in zip(axes, (force, energy)):
        ax.plot(100 * amount, values, color=co, lw=1.7, ls=ls, label=label)
        ax.plot(
            stats[2],
            values[energy.argmin()],
            "o",
            color=co,
            ms=4.7,
            clip_on=False,
            zorder=5,
        )
    print("Figure 5", label, [float(v) for v in stats])
axes[1].annotate(
    "0.667%", (0.667, -0.217), xytext=(0.76, -0.34), color=rust, fontsize=8
)
axes[0].annotate(
    "0.082%",
    (0.082, 0),
    xytext=(0.18, 60),
    arrowprops={"arrowstyle": "-", "color": navy, "lw": 0.7},
    color=navy,
    fontsize=8,
)
fig.legend(
    *axes[0].get_legend_handles_labels(),
    ncol=3,
    loc="lower center",
    frameon=False,
    fontsize=9,
    handlelength=2.7,
)
fig.subplots_adjust(left=0.108, right=0.98, top=0.895, bottom=0.28, wspace=0.48)
save(fig, "figure5")

# The two curves in each binary use the same excess enthalpy at every x.
comparison = pd.read_csv(results / "binary_comparison.csv")
series = pd.read_csv(results / "binary_sources.csv")
fluoride = pd.read_csv(results / "fluoride_heat.csv")
salt_names = {
    "LK-Cl": "LiCl--KCl", "LK-F": "LiF--KF", "NC-Cl": "NaCl--CsCl",
    "NC-F": "NaF--CsF", "NR-F": "NaF--RbF"
}
source_names = {
    "SP_ref33": "SP 33", "SP_ref88": "SP 88", "SP_ref24": "SP 24",
    "SP_ref49": "SP 49", "legacy_LK": "SP Fig. 2", "Basin": "Basin",
    "Lipkina": "Circles", "Deadmore": "Squares", "ORNL_open": "Open",
    "ORNL_filled": "Filled"
}
write("binaries", [
    [salt_names[r.system],r.solid,f"{r.deltaS:.5f}",f"{r.TL:.2f}",f"{r.TL_sym:.2f}",
     f"{r.deltaT:.2f}",f"{r.linear+0.:.2f}"] for r in comparison.itertuples()
])
write("binary-scores", [
    [salt_names[r.system],str(r.n),f"{r.rms:.2f}",f"{r.worst:.2f}",str(r.below10),
     f"{r.rms_sym:.2f}",f"{r.worst_sym:.2f}",str(r.below10_sym),f"{r.tie_K:.2f}" if np.isfinite(r.tie_K) else "---"] for r in comparison.itertuples()
])
write("binary-sources", [
    [salt_names[r.system],source_names[r.group],str(r.n),f"{r.rms:.2f}",f"{r.worst:.2f}",
     f"{r.rms_sym:.2f}",f"{r.worst_sym:.2f}"] for r in series.itertuples()
])
fig,(left,right)=plt.subplots(1,2,figsize=(6.48,3.2))
for j,r in enumerate(comparison.itertuples()):
    left.plot([r.TL_sym,r.TL],[j,j],c=navy,lw=1.4,zorder=1)
    left.scatter(r.TL_sym,j,s=52,facecolors="white",edgecolors=rust,lw=1.5,
                 label="Symmetric" if not j else None,zorder=2)
    left.scatter(r.TL,j,s=15,color=teal,label="Published" if not j else None,zorder=3)
    left.text((r.TL_sym+r.TL)/2,j-.22,f"{r.deltaT:+.2f}" if r.deltaT else "0",
              ha="center",va="bottom",fontsize=8)
left.set(yticks=range(5),yticklabels=[s.replace("--","–") for s in salt_names.values()],
         ylim=(4.43,-.77),xlim=(676,1110),xticks=[700,800,900,1000,1100],
         xlabel="Equimolar liquidus (K)")
left.grid(axis="x",color=light,lw=.7)
left.set_axisbelow(True)
left.set_title("(a)  Effect of entropy asymmetry",fontsize=9,weight="bold")
for (t,frame),color,marker in zip(fluoride.groupby("T"),[teal,navy,rust],["o","s","^"]):
    right.errorbar(frame.x,frame.error/1000,yerr=frame.width/1000,linestyle="none",
                   color=color,marker=marker,capsize=2,markersize=3.6,lw=.9,label=f"{t:.0f} K")
right.axhline(0,color=navy,lw=.7,zorder=0)
right.set(xlim=(0,1),ylim=(-1.6,2.55),xticks=[0,.25,.5,.75,1],
          xlabel="LiF mole fraction",ylabel="Calculated − measured (kJ/mol)")
right.set_title("(b)  LiF–KF mixing enthalpy",fontsize=9,weight="bold")
for ax in [left,right]:
    ax.tick_params(labelsize=8)
    ax.legend(loc="upper center",bbox_to_anchor=(.5,-.24),frameon=False,
              handletextpad=.3,columnspacing=.7,handlelength=1.,ncol=3,fontsize=8)
fig.subplots_adjust(left=.119,right=.967,bottom=.29,top=.88,wspace=.48)
save(fig,"figure6")

write("binary-eutectics", [
    [salt_names[r.system],f"{r.x_sym:.5f}",f"{r.x:.5f}", f"{r.T_sym:.2f}", f"{r.T:.2f}",
     f"{r.initial+0.:.2f}",f"{r.shift:.2f}"]
    for r in pd.read_csv(results / "binary_eutectics.csv").itertuples()
])
