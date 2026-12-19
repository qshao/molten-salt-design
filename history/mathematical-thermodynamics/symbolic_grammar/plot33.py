"""Vector figures regenerated from the scored tables."""

import matplotlib.pyplot as plt
import numpy as np
from grammar33 import read, HERE
from screen33 import panel

ink = "#16374d"
sea = "#007568"
rust = "#bb501d"
grey = "#637582"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#b0bfc4",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.color": grey,
        "ytick.color": grey,
        "text.color": ink,
        "axes.titlecolor": ink,
        "axes.titleweight": "bold",
        "pdf.fonttype": 42,
    }
)


def finish(fig, name):
    fig.savefig(
        HERE / "results" / (name + ".pdf"),
        metadata={"CreationDate": None, "ModDate": None},
        bbox_inches="tight",
        pad_inches=0.05,
    )
    plt.close(fig)


def folds():
    rows = [
        v for v in read("folds") if v["method"] == "tree_local" and v["cut"] == "S5"
    ]
    rows.sort(key=lambda v: int(v["block"][:-1]))
    fig, axs = plt.subplots(1, 2, figsize=(7.25, 2.48), sharey=True)
    for ax, metric, label in zip(
        axs, ["rms", "peak"], ["RMS error (K)", "Largest absolute error (K)"]
    ):
        x = np.array([float(r["base_" + metric]) for r in rows])
        y = np.array([float(r[metric]) for r in rows])
        j = np.arange(8)
        ax.hlines(j, x, y, color=grey, lw=1.2)
        ax.scatter(x, j, color=ink, s=29, label="Trace reference", zorder=3)
        ax.scatter(
            y,
            j,
            marker="D",
            color=rust,
            edgecolor="white",
            linewidth=0.5,
            s=21,
            label="Tree on a withheld curve",
            zorder=4,
        )
        ax.grid(axis="x", color="#dae3e5", lw=0.6)
        ax.set_axisbelow(True)
        ax.set_xlim(0, 50 if metric == "rms" else 70)
        ax.set_title(label, loc="left")
        ax.set_yticks(j, [r["block"] for r in rows])
        ax.set_ylim(7.5, -0.6)
    fig.legend(
        *axs[0].get_legend_handles_labels(),
        loc="upper center",
        bbox_to_anchor=(0.5, 0.028),
        frameon=False,
        ncol=2,
    )
    finish(fig, "folds")


def sections():
    rows = read("sections")
    fig, axes = plt.subplots(4, 2, figsize=(7.35, 7.55))
    fig.subplots_adjust(hspace=0.72, wspace=0.24)
    for ax, key, f, axis in zip(
        axes.ravel(),
        ["6a", "6b", "8a", "8b", "10a", "10b", "10c", "10d"],
        [0, 0, 1, 1, 2, 2, 2, 2],
        ["NaF", "NaF", "LiF", "CsF", "NaF", "NaF", "CsF", "CsF"],
    ):
        p = np.array(
            [
                r[4:10]
                for r in panel(f)
                if r[0] == key and r[2] == ("S5" if f == 0 else "printed")
            ]
        )
        z, a, b, t, c, d = p.T
        ax.errorbar(
            z,
            t,
            xerr=[z - a, b - z],
            yerr=[t - c, d - t],
            fmt="o",
            ms=3.5,
            elinewidth=0.65,
            color=ink,
            ecolor=grey,
            label="Marker",
            zorder=5,
        )
        for method, color, style, name in [
            ("trace", ink, "-", "Trace"),
            ("tree_local", rust, "--", "Curve withheld"),
            ("tree_full", sea, ":", "All curves used"),
        ]:
            x, y = np.array(
                [
                    [float(r["fraction"]), float(r["T"])]
                    for r in rows
                    if r["method"] == method and r["panel"] == key
                ]
            ).T
            ax.plot(x, y, ls=style, color=color, lw=1.65, label=name)
        ax.set_title(
            key
            + "   /   "
            + rows[next(i for i, r in enumerate(rows) if r["panel"] == key)]["system"],
            loc="left",
            fontsize=9,
            pad=3,
        )
        ax.set_title(
            axis + " mole fraction", loc="right", fontsize=8, pad=3, fontweight="normal"
        )
        ax.grid(axis="y", lw=0.55, color="#e0e5e9")
        ax.tick_params(labelsize=8)
    fig.supylabel("Liquidus temperature (K)", x=0.04, fontsize=10)
    fig.legend(
        *axes.ravel()[0].get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.025),
        ncol=4,
        frameon=False,
    )
    finish(fig, "sections")


if __name__ == "__main__":
    folds()
    sections()
