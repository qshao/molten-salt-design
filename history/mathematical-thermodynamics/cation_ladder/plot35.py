"""Vector figures from the saved tables."""

import numpy as np
import matplotlib.pyplot as plt
from ladder35 import read, HERE, ANIONS

ink, sea, rust, grey = "#16374d", "#007568", "#b34b1b", "#617984"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#c7d2d5",
        "axes.labelcolor": ink,
        "axes.titlecolor": ink,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "pdf.fonttype": 42,
    }
)


def finish(fig, key):
    fig.savefig(
        HERE / "results" / (key + ".pdf"),
        metadata={"CreationDate": None, "ModDate": None},
        bbox_inches="tight",
    )
    plt.close(fig)


def held():
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.4), sharey=True)
    for ax, a in zip(axes, ANIONS):
        ax.axhline(0, color=grey, lw=0.8)
        for i, (scope, color, tag) in enumerate(
            [
                ("global", ink, "Shared"),
                ("tree", rust, "Full tree"),
                ("bounded", sea, "Restricted tree"),
            ]
        ):
            v = [
                float(q["error"])
                for q in read("tree_held")
                if (q["units"], q["scope"], q["goal"], q["split"], q["anion"])
                == ("2", scope, "joint", "system", a)
            ]
            ax.bar(np.arange(6) + (i - 1) * 0.25, v, 0.237, color=color, label=tag)
        ax.set_xticks(
            range(6),
            ["Li–Na", "Li–K", "Li–Cs", "Na–K", "Na–Cs", "K–Cs"],
            rotation=30,
            ha="right",
        )
        ax.set_title(
            "Fluorides" if a == "F" else "Chlorides", loc="left", fontweight="bold"
        )
        ax.set_yticks([-200, -100, 0, 100])
    axes[0].set_ylabel("Held-out error (K)")
    axes[1].legend(frameon=False, ncol=3, bbox_to_anchor=(1, -0.28), fontsize=8)
    fig.subplots_adjust(wspace=0.12)
    finish(fig, "held")


def heat():
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.45), sharey=True)
    for ax, a, t in zip(axes, ANIONS, [1121, 1070.5]):
        rows = [
            q
            for q in read("curves")
            if q["anion"] == a and float(q["T"]) == t and q["units"] == "2"
        ]
        for r, c, ls, tag in [
            ("field-screen-relax", sea, "-", "Feature tree"),
            ("cluster_smooth", rust, "--", "Smooth blend"),
        ]:
            vals = [
                (float(q["xLi"]), float(q["HE"]) / 1000) for q in rows if q["rule"] == r
            ]
            ax.plot(*zip(*vals), ls, color=c, lw=1.9, label=tag)
        vals = [
            (float(q["xLi"]), float(q["observed"]) / 1000, float(q["width"]) / 1000)
            for q in read("tree_calorimetry")
            if q["anion"] == a
            and abs(float(q["T"]) - t) < 1
            and q["rule"] == "field-screen-relax"
            and q["units"] == "2"
        ]
        x, h, w = zip(*vals)
        ax.errorbar(
            x, h, yerr=w, fmt="o", color=ink, capsize=2, ms=4, lw=0.9, label="Measured"
        )
        ax.set_title(
            ("LiF–KF   ·   1121 K" if a == "F" else "LiCl–KCl   ·   ≈1070 K"),
            loc="left",
            fontweight="bold",
        )
        ax.set_xlabel("Lithium mole fraction")
        ax.set_ylim(-5.65, 0.25)
        ax.set_xlim(0, 1)
    axes[0].set_ylabel("Mixing enthalpy (kJ/mol)")
    axes[1].legend(frameon=False, ncol=3, bbox_to_anchor=(1, -0.23), fontsize=8)
    fig.subplots_adjust(wspace=0.12)
    finish(fig, "curves")


if __name__ == "__main__":
    held()
    heat()
