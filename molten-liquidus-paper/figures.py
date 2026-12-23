"""Original figures for the manuscript and supporting information."""

import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
import pandas as pd
from analysis import OUT, D, LIQUIDS
from equilibria import sp
from paper_data import summary, measurements

mpl.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#586b7a",
        "axes.linewidth": 0.7,
        "text.color": "#193955",
        "axes.labelcolor": "#193955",
        "xtick.color": "#193955",
        "ytick.color": "#193955",
        "pdf.fonttype": 42,
        "lines.linewidth": 1.7,
    }
)
ink = "#183857"
green = "#00786b"
red = "#b34a1d"
violet = "#664b96"

v = pd.read_csv(OUT / "seam_profiles.csv")


def setup(ax, title, xlab, ylab):
    ax.set_title(title, loc="left", fontweight="bold", fontsize=11, pad=7)
    ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.grid(axis="y", color="#e2e9ed", lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=3)


def save(fig, name):
    fig.savefig(
        D / (name + ".pdf"),
        metadata={"CreationDate": None, "ModDate": None},
        bbox_inches="tight",
        pad_inches=0.06,
    )
    fig.savefig(D / (name + ".png"), dpi=165, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


def errors():
    scores = summary(measurements()).rename(
        columns={"system": "group", "model": "name", "RMS": "rms", "maximum": "worst"}
    )
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.25))
    order = list(LIQUIDS) + ["all"]
    y = np.arange(6)
    for j, (ax, fld, title) in enumerate(
        zip(axes, ["rms", "worst"], ["A   RMS error", "B   Largest absolute error"])
    ):
        for dy, sym, name, label, clr in [
            (-0.30, "o", "DFT-SEAM", "DFT-SEAM (ours)", green),
            (-0.1, "D", "SEAM", "SEAM (ours)", violet),
            (0.10, "s", "FTsalt", "FTsalt diagrams", red),
            (0.30, "^", "SP", "Sangster–Pelton", ink),
        ]:
            r = scores[scores.name == name].set_index("group").loc[order]
            ax.scatter(
                r[fld], y + dy, marker=sym, color=clr, label=label, s=20, zorder=5
            )
        ax.set_yticks(
            y,
            ["–".join(p["salts"]) for p in LIQUIDS.values()] + ["All mixtures"]
            if j == 0
            else [""] * 6,
        )
        ax.invert_yaxis()
        ax.axhline(4.5, color="#a0acb1", lw=0.8)
        ax.set_xlim(0, [22, 42][j])
        setup(ax, title, "Error (K)", "")
        ax.grid(False, axis="y")
        ax.grid(True, axis="x", color="#e2e9ed", lw=0.6)
    fig.subplots_adjust(left=0.135, right=0.97, top=0.88, bottom=0.27, wspace=0.11)
    fig.legend(
        *axes[0].get_legend_handles_labels(), loc="lower center", ncol=2, frameon=False
    )
    save(fig, "figureS1")


def melting():
    d = measurements()
    molecular = pd.read_csv(OUT / "molecular_curves.csv")
    fig, axes = plt.subplots(3, 2, figsize=(7.65, 8.45))
    for j, (key, ax) in enumerate(zip([*LIQUIDS, "NC-F"], axes.flat)):
        p = LIQUIDS[key]
        a, b = p["salts"]
        data = d[d.system == key]
        title = f"{'ABCDEF'[j]}   {a}–{b}"
        if j == 5:
            title += " on the NaF branch"
        setup(
            ax, title, "Mole fraction of " + a, "Temperature (K)" if j % 2 == 0 else ""
        )
        prof = v[v.system == key].sort_values("x")
        x = np.unique(np.r_[np.linspace(0.001, 0.999, 400), p["x_e"]])
        current = molecular[molecular.system == key]
        ax.plot(current.x, current["T"], color=green, lw=2.1, label="DFT-SEAM (ours)")
        ax.plot(
            prof.x, prof["T"], color="#98540b", ls=":", lw=1.55, label="SEAM (ours)"
        )
        ax.plot(
            x,
            [sp(key, y) for y in x],
            ls="--",
            color=ink,
            lw=1.25,
            label="Sangster–Pelton",
        )
        ax.set_xlim(0, 1)
        for oak, series in data.groupby(data.study.eq("ORNL")):
            ax.scatter(
                series.x,
                series.observed,
                marker="^" if oak else "o",
                s=25 if oak else 20,
                edgecolors=red,
                facecolors="white",
                zorder=5,
                label="Measured",
            )
        if j == 5:
            ax.set(xlim=(0.38, 0.74), ylim=(994, 1190))
    items = axes.flat[0].get_legend_handles_labels()[0]
    fig.legend(
        handles=items,
        loc="lower center",
        ncol=2,
        frameon=False,
        fontsize=9.6,
    )
    fig.subplots_adjust(hspace=0.64, wspace=0.245, bottom=0.145)
    save(fig, "figure1")


def fluoride_series():
    obs = measurements().query("system=='NC-F'")
    curve = (
        pd.read_csv(OUT / "molecular_curves.csv")
        .query("system=='NC-F'")
        .sort_values("x")
    )
    assert len(obs) == 12
    np.testing.assert_allclose(
        np.interp(obs.x, curve.x, curve["T"]), obs["DFT-SEAM"], rtol=0, atol=0.001
    )
    fig, (a, b) = plt.subplots(
        2, 1, sharex=True, figsize=(7.25, 5.8), height_ratios=(1.25, 1)
    )
    setup(a, "A   NaF–CsF liquidus", "", "Temperature (K)")
    setup(b, "B   Calculated minus observed", "Mole fraction of NaF", "Deviation (K)")
    a.plot(curve.x, curve["T"], color=green, label="DFT-SEAM (ours)")
    b.axhline(0, lw=0.8, c=ink)
    for ax, values in [(a, obs.observed), (b, obs["DFT-SEAM"] - obs.observed)]:
        ax.scatter(
            obs.x,
            values,
            s=25,
            edgecolors=red,
            facecolors="white",
            lw=1.15,
            zorder=4,
            label="Lipkina et al.",
        )
    a.set(xlim=(0, 1), ylim=(850, 1310), yticks=[900, 1000, 1100, 1200, 1300])
    b.set(ylim=(-12, 12), yticks=[-10, -5, 0, 5, 10], xticks=np.linspace(0, 1, 11))
    top = a.get_legend_handles_labels()[0]
    fig.legend(
        handles=[
            top[0],
            top[1],
        ],
        loc="lower center",
        ncol=2,
        fontsize=9,
        columnspacing=1.1,
        handletextpad=0.5,
        frameon=False,
    )
    fig.subplots_adjust(bottom=0.18, top=0.93, hspace=0.32, left=0.13, right=0.97)
    save(fig, "figureS2")


if __name__ == "__main__":
    fluoride_series()
    melting()
    errors()
