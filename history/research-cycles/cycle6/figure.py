"""Cycle 6 tradeoff and the two measurements that constrain the Na-K-Cs rule."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt

p = Path(__file__).resolve().parent / "results"
d = pd.read_csv(p / "screen.csv").set_index("model")
t = pd.read_csv(p / "temperatures.csv")
b = t[t.model.eq("study38") & t.id.str.isnumeric()]
f = b.groupby("system").error_K.apply(lambda z: (z * z).mean())
navy = "#16364c"
green = "#007970"
red = "#b94b28"
grey = "#99a9b4"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": grey,
        "xtick.color": navy,
        "ytick.color": navy,
    }
)
fig, (ax, bx) = plt.subplots(
    1, 2, figsize=(12.4, 5.6), gridspec_kw={"width_ratios": [1.12, 1]}
)
fig.subplots_adjust(left=0.078, right=0.97, bottom=0.22, top=0.76, wspace=0.3)
fig.text(0.062, 0.915, "Why the lowest peak did not win", fontsize=20, weight="bold")
fig.text(
    0.063,
    0.85,
    "Retrospective search   /   391 temperatures   /   34 common-halide systems",
    fontsize=11,
)
for a in [ax, bx]:
    a.set_axisbelow(True)
    a.grid(axis="y", color="#dce3e6", lw=0.65)
ax.set_title(
    "A    Equal weight for each system", loc="left", weight="bold", fontsize=11
)
for ix, c, label in [
    (d.entries > 10, grey, "Over budget"),
    (d.entries <= 10, green, "Within budget"),
]:
    g = d[ix]
    ax.scatter(
        g.equal_system_rms_K,
        g.peak_K,
        c=c,
        s=17,
        alpha=0.65,
        label=label,
        edgecolors="none",
    )
ax.scatter(
    np.sqrt(f.mean()),
    b.error_K.abs().max(),
    c=navy,
    s=90,
    marker="*",
    label="Study 38",
    zorder=4,
)
ax.set_xlabel("Equal-system RMS error (K)")
ax.set_ylabel("Worst absolute error (K)")
ax.legend(frameon=False, loc="upper left", fontsize=9)
v = d.loc["edit_b4_shell"]
ax.scatter(v.equal_system_rms_K, v.peak_K, s=42, c=red, zorder=5)
ax.annotate(
    "12 choices, 53.49 K",
    (v.equal_system_rms_K, v.peak_K),
    xytext=(0.30, 0.055),
    textcoords="axes fraction",
    arrowprops={"arrowstyle": "->", "color": red},
    color=red,
)
ax.set_ylim(bottom=42)
bx.set_title(
    "B    Signed errors at three records", loc="left", weight="bold", fontsize=11
)
bx.axhspan(-10, 10, color="#def1ea")
bx.axhline(0, color=navy, lw=0.7)
for j, (model, label, c) in enumerate(
    [("study38", "Study 38", navy), ("edit_b4_shell", "12 choices", red)]
):
    r = t[t.model.eq(model)].set_index("id").loc[["751", "15", "524"]]
    bars = bx.bar(
        np.arange(3) + (j - 0.5) * 0.33, r.error_K, width=0.30, label=label, color=c
    )
    bx.bar_label(bars, fmt="%+.1f", padding=3, fontsize=9)
bx.set_xticks(range(3), ["Na–K–Cs F\n751", "Na–K–Cs F\n15", "Na–K–Rb F\n524"])
bx.set_ylim(-80, 84)
bx.set_ylabel("Predicted minus observed (K)")
bx.legend(ncol=2, loc="lower right", frameon=False, fontsize=9)
fig.text(
    0.063,
    0.056,
    "Green band marks ±10 K. The modified tree improves records 751 and 524 but pushes record 15 past 40 K.",
    fontsize=10,
)
for ext in ["pdf", "png"]:
    fig.savefig(
        p / ("tradeoff." + ext),
        dpi=155,
        metadata={
            "Creator": "Cycles 4–6",
            **({"CreationDate": None} if ext == "pdf" else {}),
        },
    )
