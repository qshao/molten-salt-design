"""Plot common liquidus comparisons and the two withheld isopleths."""

from audit import OUT, DATA
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D


def run():
    df = pd.read_csv(OUT / "matched.csv")
    curves = pd.read_csv(OUT / "lkc_curves.csv")
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.7), height_ratios=[1, 0.85])
    colors = ["#075e74", "#c55320", "#815597", "#617480"]
    for j, panel in enumerate(["8a", "8b"]):
        a = ax[0, j]
        g = df[df.panel == panel]
        k = 0 if j == 0 else 2
        x = np.array([DATA[i].x[k] for i in g.id])
        a.plot(x, g.T_K, "ko", ms=4, zorder=10)
        for key, col, style in [
            ("joint", colors[1], "-"),
            ("8b" if j == 0 else "8a", colors[2], "--"),
        ]:
            h = curves[(curves.training == key) & (curves.panel == panel)]
            a.plot(h.x, h["T"], style, lw=1.6, color=col)
        a.set_title(
            ["8a    KF/CsF = 0.25", "8b    KF/LiF = 0.5385"][j],
            loc="left",
            weight="bold",
        )
        a.set_xlabel(["LiF mole fraction", "CsF mole fraction"][j])
        a.set_ylabel("Temperature (K)")
    s = pd.read_csv(OUT / "scores.csv")
    for j, kind in enumerate(("rms", "peak")):
        a = ax[1, j]
        names = ["8a", "8b", "10a", "10b", "10c", "primary"]
        for i, m in enumerate(["study38", "SP", "Dixon"]):
            g = s[s.model == m].set_index("panel").loc[names]
            a.scatter(
                np.arange(len(g)) + 0.18 * (i - 1),
                g[kind],
                color=[colors[0], colors[3], colors[1]][i],
                label=["Study 38", "Project SP", "Dixon curve"][i],
                s=40,
                marker=["o", "^", "s"][i],
                zorder=5,
            )
        a.set_xticks(range(6), names[:-1] + ["Pooled"])
        a.set_title(
            ["RMS error (K)", "Largest absolute error (K)"][j],
            loc="left",
            weight="bold",
        )
        a.axhline(10, color="#555", ls=":", lw=1)
        a.set_ylim(0, 66 if j else 48)
    for a in ax.flat:
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="y", alpha=0.2)
    fig.legend(
        handles=[
            Line2D([], [], color="k", ls="", marker="o", ms=5, label="Upper markers"),
            Line2D([], [], color=colors[1], label="Both sections used"),
            Line2D([], [], color=colors[2], ls="--", label="This section withheld"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, 0.944),
        ncol=3,
        frameon=False,
    )
    fig.legend(
        *ax[1, 0].get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.009),
        ncol=3,
        frameon=False,
    )
    fig.suptitle(
        "LiF–KF–CsF feasibility and the matched fluoride comparison",
        weight="bold",
        fontsize=16,
    )
    fig.subplots_adjust(
        left=0.09, right=0.97, bottom=0.115, top=0.836, hspace=0.52, wspace=0.25
    )
    for ext in ("pdf", "png"):
        fig.savefig(OUT / ("validation." + ext), dpi=145)


if __name__ == "__main__":
    run()
