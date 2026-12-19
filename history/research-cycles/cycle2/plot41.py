"""Figures for the two independent sources of model discrimination."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from context41 import OUT, read

blue = "#28527b"
ink = "#173249"
green = "#047065"
red = "#bb4d2f"
gray = "#60778b"


def render():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.spines.left": False,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "text.color": ink,
            "pdf.fonttype": 42,
            "axes.edgecolor": "#d0d9df",
        }
    )
    fig = plt.figure(figsize=(11.6, 6.35))
    fig.text(
        0.055,
        0.93,
        "Two tests that constrain the next liquid model",
        fontsize=19,
        weight="bold",
    )
    fig.text(
        0.055,
        0.874,
        "The paired readings test a common prediction. The bound tests an entire family of additional cluster states.",
        fontsize=11,
        color=gray,
    )
    a, b = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.2, 1]})
    fig.subplots_adjust(left=0.177, right=0.96, bottom=0.295, top=0.735, wspace=0.38)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=6)
    a.set_title(
        "A    Heating and cooling on the same feed",
        loc="left",
        fontsize=11,
        pad=28,
        weight="bold",
    )
    tab = [r for r in read(OUT / "protocol_pairs.csv") if r["model"] == "study38"]
    tab.sort(key=lambda r: float(r["worst"]))
    y = np.arange(len(tab))
    a.axvspan(-10, 10, color="#e3f3ed")
    a.axvline(0, color=green, lw=0.75, zorder=0)
    a.grid(axis="x", color="#e6ecf0")
    p = np.array([float(r["prediction"]) for r in tab])
    h = p - [float(r["heat_K"]) for r in tab]
    c = p - [float(r["cool_K"]) for r in tab]
    a.hlines(y, h, c, color=gray)
    a.scatter(h, y + 0.065, color=red, s=21, label="Heating", zorder=3)
    a.scatter(c, y - 0.065, color=blue, s=21, label="Cooling", zorder=3)
    a.set_yticks(
        y,
        [r["system"] + "   " + r["heat"] + " / " + r["cool"] for r in tab],
        fontsize=8.6,
    )
    a.set_xlim(-59, 15)
    a.set_xlabel("Study 38 minus reported temperature (K)", labelpad=9)
    a.legend(
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(-0.03, 1.125),
        ncol=2,
        fontsize=8,
    )
    a.text(-41, 8, "S5", fontsize=9, color=red, weight="bold", va="center")
    b.set_title(
        "B    NaF–KF–CsF, IDs 15 and 751",
        loc="left",
        fontsize=11,
        pad=28,
        weight="bold",
    )
    tab = [
        r
        for r in read(OUT / "shell_joint_verified.csv")
        if r["model"] == "study38" and float(r["cap"]) == 6 and float(r["H"]) == 0
    ]
    x = [int(r["n"]) for r in tab]
    v = np.array([float(r["min_Jmol"]) for r in tab]) / 1000
    b.bar(x, v, width=4, color=[green if z > 0 else "#bac7d3" for z in v])
    b.axhline(0, color=ink, lw=0.8)
    b.set_xticks(x)
    b.set_ylim(-0.65, 1.9)
    for i, z in zip(x, v):
        b.text(
            i,
            z + 0.06 if z > 0 else -0.24,
            float("%.2f" % z) if z > 0 else "?",
            ha="center",
            fontsize=8,
            color=ink,
        )
    b.grid(axis="y", color="#e6ecf0")
    b.set_xlabel("Cation draws per neighborhood", labelpad=9)
    b.set_ylabel("Minimum exclusion margin (kJ/mol)")
    b.text(
        0,
        1.055,
        "Study 38 + one partition, W = s = 6, fixed weights",
        transform=b.transAxes,
        color=gray,
        fontsize=8,
    )
    fig.text(
        0.055,
        0.17,
        "A    Seven pairs meet the strict ±10 K target (green band). The two large discrepancies survive either protocol.",
        fontsize=10,
    )
    fig.text(
        0.055,
        0.124,
        "B    Positive margins exclude every allowed population at nominal feeds. A question mark means the bound is inconclusive.",
        fontsize=10,
    )
    fig.text(
        0.055,
        0.058,
        "18 DEC 2026     /     CYCLE 2         L = Li, N = Na, K = K, R = Rb, C = Cs.  Protocol pairs are correlated.  Digitization sensitivity is reported separately.",
        color=gray,
        fontsize=8,
    )
    fig.savefig(
        OUT / "comparison.pdf", metadata={"CreationDate": None, "ModDate": None}
    )
    plt.close(fig)


if __name__ == "__main__":
    render()
