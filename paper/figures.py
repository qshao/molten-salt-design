"""Generate article graphics and tables from archived data and independently checked bounds."""

from pathlib import Path
from fractions import Fraction as F
import subprocess
import os
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from scipy.optimize import brentq
from saltbounds.design import confirm_designs, confirm_assay
from saltbounds.data import observations, load_json, require
from saltbounds.kernels import piecewise
from saltbounds.thermo import drive
from saltbounds.metrics import benchmark

here = Path(__file__).resolve().parent
os.chdir(here)
base = here.parent / "history"
src = base / "research-cycles/frontiers/results/forecast"
ids, good = confirm_designs(src)
confirmed = confirm_assay(src, good)
data = observations()


def df(name):
    return pd.read_csv(src / (name + ".csv"))


def write(name, rows):
    Path(name + ".tex").write_text(
        "".join(" & ".join(map(str, row)) + r" \\" + "\n" for row in rows)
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
    plt.close(fig)


rows = []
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
            *([f"{y:.3f}" for y in vals] if r else ["input"] + ["--"] * 4),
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
            ("bounds", "Phase interval midpoint"),
            ("linear", "Linear temperature"),
            ("PCHIP", "Monotone cubic"),
            ("study38_resid", "Study 38 + linear residual"),
            ("SP_resid", "SP + linear residual"),
            ("study38", "Study 38"),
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
fig, (a, b) = plt.subplots(
    1, 2, figsize=(6.45, 2.95), gridspec_kw={"width_ratios": [1.25, 1]}
)
curve = df("decision_curve").sort_values("x")
a.plot(curve.x, curve.t, color=navy, lw=1.4, label="Stable example")
for status, mark, col, label in [
    (True, "s", teal, "Input"),
    (False, "o", rust, "Withheld"),
]:
    xy = np.array(
        [(float(x), float(t)) for i, (x, t) in data.items() if (i in ids) == status]
    )
    a.scatter(
        *xy.T,
        marker=mark,
        c=col,
        s=29,
        label=label,
        edgecolors="white",
        linewidth=0.6,
        zorder=5,
    )
a.set(
    xlabel="LiCl mole fraction",
    ylabel="Liquidus temperature (K)",
    xlim=(0, 1),
    ylim=(590, 1070),
    title="(a)   One admissible liquid",
)
a.legend(frameon=False, fontsize=8, loc="upper right", handlelength=1.4)
b.axvspan(0, 2, color=light)
b.axvline(10, ls="--", color=rust, lw=1.2)
p = df("design_predict24").sort_values("x")
b.set(
    yticks=np.arange(7),
    yticklabels=[f"{x:.4f}" for x in p.x],
    xlabel="Magnitude (K)",
    xlim=(0, 10.6),
    ylim=(-0.55, 8.7),
    title="(b)   Seven withheld feeds",
)
b.hlines(np.arange(7), p.error.abs(), p.max_measurement_error, color="#8097A5", lw=1)
b.scatter(p.error.abs(), np.arange(7), color=teal, s=25, label="Absolute error")
b.scatter(
    p.max_measurement_error,
    np.arange(7),
    marker="|",
    s=80,
    lw=2,
    color=navy,
    label="Upper bound",
)
b.legend(frameon=False, loc="upper left", fontsize=8, handlelength=1)
fig.subplots_adjust(left=0.107, right=0.986, bottom=0.19, top=0.87, wspace=0.4)
save(fig, "figure1")

fig, (a, b) = plt.subplots(1, 2, figsize=(6.45, 2.9))
case = next(
    r for r in load_json(src / "opponents.json") if r["name"] == "B11" and r["L"] == 24
)
xx = np.linspace(0.30, 0.5, 101)
temps = []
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
    a.plot(xx, y, color=c, ls=["-", "--"][j], lw=1.6, label=["Liquid A", "Liquid B"][j])
    a.plot(0.4, y[50], "o", color=c, ms=5)
a.errorbar(
    [0.3, 0.5],
    [904.15, 727.15],
    yerr=2,
    fmt="s",
    color=navy,
    ms=4,
    capsize=3,
    label="Input",
)
a.set(
    xlim=(0.29, 0.51),
    xticks=np.arange(0.3, 0.51, 0.05),
    xlabel="LiCl mole fraction",
    ylabel="Liquidus temperature (K)",
    title="(a)   Omit 40 mol% LiCl",
)
a.legend(loc="upper right", frameon=False, fontsize=8, handlelength=1.6)
b.axhspan(16, 25, color="#FAE9DE")
b.axhline(16, color=rust, lw=1, ls="--")
b.plot(xx, temps[1] - temps[0], color=navy, lw=1.7)
b.scatter(0.4, temps[1][50] - temps[0][50], color=navy, s=22)
b.text(0.4, 23, "21.81 K", ha="center", fontsize=8, weight="bold")
b.text(0.305, 16.65, "16 K", color=rust, fontsize=8)
b.set(
    xlabel="LiCl mole fraction",
    ylabel="Liquid B minus liquid A (K)",
    title="(b)   Ambiguity between feeds",
    ylim=(-5, 26),
    xlim=(0.29, 0.51),
    xticks=np.arange(0.3, 0.51, 0.05),
)
fig.subplots_adjust(left=0.1, right=0.98, top=0.87, bottom=0.2, wspace=0.42)
save(fig, "figure2")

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
        label=f"{n} inputs, δ = {dx:g}",
        lw=1.3,
        ms=4,
    )
a.axhline(10, color="0.45", ls="--", lw=0.9)
a.set(
    xlabel="Partial heat allowance (J/mol)",
    ylabel="Maximum upper bound (K)",
    title="(a)   Thermal sensitivity",
    ylim=(7.3, 19.8),
)
a.legend(frameon=False, fontsize=8, loc="upper left")
a.set_xticks([0, 50, 100, 150, 200, 250])
b.axhspan(-10, 10, color=light)
b.axhline(0, color="0.5", lw=0.8)
for label, mark, color in [("SP_ref33", "o", teal), ("SP_ref88", "^", rust)]:
    rows = df("across").query("source==@label")
    b.scatter(
        rows.x, rows.error, marker=mark, s=24, color=color, label="Series " + label[-2:]
    )
b.legend(frameon=False, fontsize=8, loc="upper left", handlelength=1)
b.set(
    xlabel="LiCl mole fraction",
    ylabel="Prediction minus reading (K)",
    title="(b)   Historical transfer",
    ylim=(-13, 34),
    xlim=(0, 1),
)
fig.subplots_adjust(left=0.1, right=0.98, top=0.87, bottom=0.18, wspace=0.42)
save(fig, "figure3")

fig = plt.figure(figsize=(49 / 25.4, 59 / 25.4))
a = fig.add_axes([0.1, 0.34, 0.8, 0.41])
a.plot(curve.x, curve.t, color=navy, lw=1)
for i, (x, t) in data.items():
    a.plot(
        float(x),
        float(t),
        "s" if i in ids else "o",
        ms=3.5,
        color=teal if i in ids else rust,
    )
a.set(xticks=[], yticks=[], xlabel="LiCl mole fraction →")
a.xaxis.label.set_size(7)
fig.text(0.5, 0.90, "LiCl–KCl liquidus", ha="center", weight="bold", fontsize=10)
fig.text(0.46, 0.81, "7 inputs", color=teal, ha="right", fontsize=8, weight="bold")
fig.text(0.54, 0.81, "7 withheld", color=rust, ha="left", fontsize=8, weight="bold")
fig.text(0.5, 0.14, "Worst error  3.55 K", ha="center", weight="bold", fontsize=9)
fig.text(0.5, 0.055, "Conditional bound < 8.70 K", ha="center", fontsize=8)
save(fig, "graphical")
