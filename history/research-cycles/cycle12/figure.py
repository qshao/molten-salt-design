"""Plot the limiting comparison in each cycle."""

from loops import OUT, ROOT
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

teal = "#00786e"
blue = "#253e60"
orange = "#b74823"
plt.rcParams.update(
    {
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": blue,
        "axes.labelcolor": blue,
        "axes.edgecolor": "#adbcc8",
        "xtick.color": blue,
        "ytick.color": blue,
    }
)
fig, ax = plt.subplots(1, 3, figsize=(13, 4.35))
fig.subplots_adjust(left=0.063, right=0.985, wspace=0.38, bottom=0.205, top=0.72)
fig.text(
    0.023,
    0.91,
    "Three tests of molten-salt phase equilibrium",
    weight="bold",
    fontsize=18,
)
fig.text(
    0.023,
    0.835,
    "The 10 K target requires a stronger composition response, credible reference data and a stable liquid.",
    fontsize=11,
)
for i, title in enumerate(["10    NaF–KF–CsF", "11    LiF–RbF", "12    LiF–KF–CsF"]):
    ax[i].set_title(title, loc="left", fontsize=13, fontweight="bold", pad=12)
    ax[i].grid(axis="y", alpha=0.24)
    ax[i].set_axisbelow(True)
d = (
    pd.read_csv(ROOT / "cycle10/results/vertices.csv")
    .query("i==15 and j==751 and vertex=='N'")
    .set_index("model")
)
a = ax[0]
x = np.arange(2)
for j, (k, c, txt) in enumerate([("C", teal, "Composition"), ("Q", orange, "Thermal")]):
    r = a.bar(
        x + (j - 0.5) * 0.32, d.loc[["study38", "SP"], k], 0.3, color=c, label=txt
    )
    a.bar_label(r, fmt="%.2f", padding=2)
a.set_xticks(x, ["Study 38", "SP"])
a.set_ylim(0, 3.8)
a.set_ylabel("NaF trial, J mol⁻¹ K⁻¹")
a.legend(ncol=2, frameon=False, loc="upper left", fontsize=9)
b = ax[1]
d = pd.read_csv(ROOT / "cycle11/results/archive.csv")
for j, (k, c, txt) in enumerate([("study38", blue, "Study 38"), ("SP", teal, "SP")]):
    y = [
        np.sqrt(np.mean(d[(d.model == k) & (d.source == s)].err_K ** 2))
        for s in ["1170", "2548"]
    ]
    assert np.isfinite(y).all()
    r = b.bar(x + (j - 0.5) * 0.32, y, 0.3, color=c, label=txt)
    b.bar_label(r, fmt="%.1f", padding=2)
b.set_xticks(x, ["ORNL-1170", "ORNL-2548"])
b.set_ylabel("Upper-curve RMS error, K")
b.set_ylim(0, 44)
b.legend(ncol=2, frameon=False, loc="upper left")
a = ax[2]
d = (
    pd.read_csv(OUT / "splits.csv")
    .query("id==741 and model=='diag_4_pol_dist'")
    .set_index("where")
)
v = d.loc[["target", "root"], "split_1pct"]
r = a.bar(x, v, color=[orange, orange], width=0.5)
a.axhline(0, color=blue, lw=1)
a.bar_label(r, fmt="%.3f", padding=3)
a.set_xticks(x, ["Reported T", "Model root"])
a.set_ylim(-0.21, 0.02)
a.set_ylabel("Split minus uniform G, J mol⁻¹")
for a, caption in zip(
    ax,
    [
        "Composition must exceed thermal.",
        "The preferred model reverses.",
        "A 1% relative split lowers G.",
    ],
):
    a.text(0, -0.255, caption, transform=a.transAxes, fontsize=10, weight="bold")
fig.savefig(OUT / "comparison.pdf", metadata={"CreationDate": None})
fig.savefig(OUT / "comparison.png", dpi=145)
