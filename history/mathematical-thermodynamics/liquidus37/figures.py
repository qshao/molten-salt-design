"""Plot computed curves and source markers. No smoothing across branch changes."""

import csv
from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

P = Path(__file__).resolve().parent


def data(name):
    with (P / "results" / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def xy(rows, key):
    return np.array([float(r[key]) for r in rows])


def select(rows, m, p):
    return [r for r in rows if r["law"] == m and r["panel"] == p]


mpl.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#b9c6cf",
        "text.color": "#16334a",
        "axes.labelcolor": "#16334a",
        "xtick.color": "#425c70",
        "ytick.color": "#425c70",
        "xtick.major.size": 3,
        "ytick.major.size": 0,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "pdf.fonttype": 42,
    }
)
C = data("curves")
D = data("points")
S = data("switches")
palette = {
    "SP": ("#8f7cab", ":", "SP extension"),
    "V12": ("#1e6baf", "--", "V12"),
    "Vlocal": ("#c45312", "-", "V12 + exchange"),
}


def panel(ax, p, title, xlabel):
    obs = select(D, "JV12", p)
    x, y = xy(obs, "x"), xy(obs, "T")
    ax.errorbar(
        x,
        y,
        xerr=[x - xy(obs, "xlo"), xy(obs, "xhi") - x],
        yerr=[y - xy(obs, "lo"), xy(obs, "hi") - y],
        fmt="o",
        ms=4.5,
        color="#152d3e",
        ecolor="#708494",
        elinewidth=0.9,
        mec="white",
        mew=0.5,
        label="Reported upper markers",
        zorder=5,
    )
    for law, (color, ls, name) in palette.items():
        r = select(C, law, p) + select(S, law, p)
        r.sort(key=lambda u: float(u["x"]))
        ax.plot(xy(r, "x"), xy(r, "T"), c=color, linestyle=ls, lw=1.95, label=name)
    for r in select(S, "Vlocal", p):
        ax.plot(
            float(r["x"]),
            float(r["T"]),
            "D",
            ms=5,
            color=palette["Vlocal"][0],
            mec="white",
            mew=0.6,
            zorder=6,
        )
    ax.grid(axis="y", c="#d9e2e6", lw=0.7)
    ax.set_title(title, pad=8)
    ax.set_xlabel(xlabel + "  (mol%)")
    ax.set_ylabel("Temperature (K)")
    ax.set_axisbelow(True)


def header(fig, h, sub, ax):
    fig.text(0.068, 0.955, h, fontsize=18, weight="bold", va="top")
    fig.text(0.069, 0.895, sub, fontsize=10.5, va="top")
    handles, labels = ax.get_legend_handles_labels()
    handles.append(
        mpl.lines.Line2D(
            [], [], marker="D", ms=5, color=palette["Vlocal"][0], ls="none"
        )
    )
    labels.append("First solid changes with exchange")
    fig.legend(
        handles,
        labels,
        ncol=5,
        loc="upper left",
        bbox_to_anchor=(0.057, 0.862),
        frameon=False,
        fontsize=9.3,
        columnspacing=1.3,
    )


with PdfPages(P / "liquidus.pdf", metadata={"CreationDate": None}) as pdf:
    fig, axs = plt.subplots(1, 2, figsize=(12, 6.7))
    fig.subplots_adjust(left=0.071, right=0.98, wspace=0.23, top=0.735, bottom=0.235)
    panel(axs[0], "8a", "A    KF / CsF = 0.25", "LiF")
    panel(axs[1], "8b", "B    KF / LiF = 0.5385", "CsF")
    header(
        fig,
        "LiF–KF–CsF    /    Where does the first solid change?",
        "The added term shifts the minima and changes which crystal forms first. Panel A still misses the LiF-rich branch.",
        axs[0],
    )
    axs[1].axvline(35, c="#68838b", alpha=0.55, linewidth=0.8)
    axs[1].text(35, 778, "  35 mol% CsF", fontsize=9, va="top")
    fig.text(
        0.069,
        0.115,
        "At 35 mol% CsF in panel B, V12 predicts KF at 671.6 K. Adding exchange predicts LiCsF₂ at 701.5 K.",
        weight="bold",
        fontsize=11,
    )
    fig.text(
        0.069,
        0.061,
        "Dixon et al. (2024), Fig. 8. Bars show the ±2 pixel reading sensitivity. Crystal identities are model predictions. SP uses the study’s solid phases.",
        fontsize=9,
    )
    pdf.savefig(fig)
    fig.savefig(P / "liquidus.png", dpi=150)
    plt.close(fig)
    for n, pairs in enumerate(
        [
            [
                ("6a", "A    LiF–NaF–CsF   •   6a", "NaF"),
                ("6b", "B    LiF–NaF–CsF   •   6b", "NaF"),
            ],
            [
                ("10a", "A    NaF–KF–CsF   •   10a", "NaF"),
                ("10b", "B    NaF–KF–CsF   •   10b", "NaF"),
                ("10c", "C    NaF–KF–CsF   •   10c", "CsF"),
                ("10d", "D    NaF–KF–CsF   •   10d", "CsF"),
            ],
        ]
    ):
        fig, axs = plt.subplots(1 + n, 2, figsize=(12, 6.7 + 3.1 * n))
        fig.subplots_adjust(
            left=0.08,
            right=0.98,
            wspace=0.26,
            top=0.74 + 0.04 * n,
            bottom=0.21 - 0.08 * n,
            hspace=0.46,
        )
        for ax, items in zip(axs.flat, pairs):
            panel(ax, *items)
        header(
            fig,
            [
                "Composition labels matter in LiF–NaF–CsF",
                "A persistent discrepancy in NaF–KF–CsF",
            ][n],
            [
                "The two cuts use the ratios implied by supplement S5. The published caption gives a different ratio for 6b.",
                "Panel A has three increasing observations. Both V12 variants predict a minimum inside the measured span.",
            ][n],
            axs.flat[0],
        )
        fig.text(
            0.075,
            0.067,
            "The selective term is zero here, so the orange curve covers V12. Symbols are from Dixon et al. (2024). Bars show reading sensitivity only.",
            fontsize=9.5,
        )
        pdf.savefig(fig)
        plt.close(fig)
