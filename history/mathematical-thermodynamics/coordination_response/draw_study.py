"""Generate vector figures from the study outputs."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap, BoundaryNorm
from probe import observations
from intervals import OUT
from robust import rows
from phase import edge, markers, BINARIES
from model import state
from population import FIXED, reference, TILT
from environment import ANCHOR, distribution
from evaluate import liquidus
from sharing import CENTRAL
from tail import reference_rows, arr
from independent import heat, series
from calvet import CALVET
from scores import LI_DP
from heavy_transfer import function, rules

INK = "#16374D"
TEAL = "#007568"
SEA = "#53AFA1"
GOLD = "#AD4F1D"
BLUE = "#465993"
MUTE = "#687D8A"
PALE = "#E5F3EF"
DUST = "#D6E1E5"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10.3,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 9,
        "axes.labelcolor": INK,
        "axes.edgecolor": DUST,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": "#E4EBEC",
        "grid.linewidth": 0.65,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "axes.titlecolor": INK,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "lines.linewidth": 1.9,
        "pdf.fonttype": 42,
        "mathtext.fontset": "dejavusans",
    }
)
G = reference_rows()


def done(fig, name):
    fig.savefig(
        OUT / (name + ".pdf"),
        bbox_inches="tight",
        pad_inches=0.06,
        metadata={"CreationDate": None},
    )
    plt.close(fig)


def lines():
    return [
        Line2D([0], [0], color=c, lw=2, label=k)
        for k, c in [("Original", MUTE), ("Anchored field", TEAL)]
    ]


def paired():
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(7.35, 2.76), gridspec_kw={"width_ratios": [1, 1.14]}
    )
    fig.subplots_adjust(wspace=0.35, bottom=0.19)
    for m, c in [("fixed", MUTE), ("anchored_field", TEAL)]:
        z = np.sort(
            np.abs(
                [
                    float(p["scaled"])
                    for g in ("H1121", "H1176", "H1360", "Cp_beil", "assay", "fusion")
                    for p in G[m][g]
                    if p["scaled"] != "nan"
                ]
            )
        )[::-1]
        a.plot(np.arange(1, 13), z[:12], "-o", ms=4, color=c)
    a.axhline(1, ls=":", lw=1.2, color=GOLD)
    a.axhspan(0, 1, color=PALE, zorder=-1)
    a.set(
        ylim=(0, 2.23),
        xlim=(0.5, 12.4),
        xticks=[1, 3, 6, 9, 12],
        xlabel="Rank by absolute error",
        ylabel="Error / reported scale",
    )
    a.set_title("Largest 12 of 27 errors")
    a.legend(handles=lines(), loc="upper right")
    for i, (m, c) in enumerate([("fixed", MUTE), ("anchored_field", TEAL)]):
        r = np.array(
            [float(v["worst"]) for v in rows("grid_balance") if v["model"] == m]
        )
        b.plot(np.arange(1, 442), np.sort(r), color=c)
        b.text(
            426,
            r.max() + 0.06,
            f"{r.max():.2f}",
            fontsize=8,
            color=c,
            ha="right",
            va="bottom",
            fontweight="bold",
        )
    b.axhline(2, ls=":", lw=1.2, color=GOLD)
    b.set(
        xlim=(0, 455),
        ylim=(1.0, 3.45),
        yticks=[1, 1.5, 2, 2.5, 3],
        xlabel="Scenarios sorted separately",
        xticks=[1, 110, 220, 330, 441],
        ylabel="Worst error / scale",
    )
    b.set_title("Worst error in each scenario")
    done(fig, "tails")


def grid():
    fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.66))
    fig.subplots_adjust(wspace=0.26, left=0.09, right=0.92, bottom=0.23, top=0.86)
    q = rows("grid_balance")
    colors = ListedColormap(
        ["#D6EAE2", "#72BDAF", "#FAD7A2", "#DA7B49", "#983C2F", "#602A2A"]
    )
    sc = BoundaryNorm(np.arange(-0.5, 6.5), 6)
    for a, m, label in zip(
        axs,
        ["fixed", "anchored_add", "anchored_field"],
        ["Original", "Additive field", "Mixed field"],
    ):
        v = (
            np.array([float(r["above1p5"]) for r in q if r["model"] == m])
            .reshape(21, 21)
            .T
        )
        a.grid(False)
        im = a.imshow(v, cmap=colors, origin="lower", norm=sc, interpolation="nearest")
        a.set(
            xticks=[0, 10, 20],
            xticklabels=["−1", "0", "+1"],
            yticks=[0, 10, 20],
            yticklabels=["−1", "0", "+1"],
        )
        a.set_title(label + "   " + str(int((v >= 2).sum())) + "/441", fontsize=9.1)
        a.scatter([10], [10], marker="+", s=52, color=INK, lw=1.4)
    axs[0].set_ylabel("1360 K shift")
    axs[1].set_xlabel("1176 K shift in interpolation scales")
    c = fig.colorbar(
        im, cax=fig.add_axes([0.937, 0.23, 0.013, 0.63]), ticks=np.arange(6)
    )
    c.ax.tick_params(length=0, pad=5)
    done(fig, "grid")


def calorimetry():
    fig, axs = plt.subplots(
        2, 3, figsize=(7.6, 4.55), gridspec_kw={"height_ratios": [1.15, 1]}
    )
    fig.subplots_adjust(hspace=0.23, wspace=0.21, top=0.81, bottom=0.13)
    for j, (label, (x, t, h, b)) in enumerate(
        [(k, u) for k, u in observations().items() if k.startswith("H")]
    ):
        a, r = axs[:, j]
        a.set_title(str(int(t[0])) + " K")
        u = np.linspace(0.0, 1.0, 201)
        for m, c in [(FIXED, MUTE), (ANCHOR, TEAL)]:
            a.plot(u, state(edge(u, (0, 2)), float(t[0]), m).h / 1000, color=c, lw=1.75)
            e = arr(G[m.name][label], "scaled")
            r.plot(
                x,
                e,
                "o" if m == ANCHOR else "s",
                color=c,
                ms=4,
                mfc=c if m == ANCHOR else "white",
            )
        ok = np.isfinite(b)
        a.errorbar(
            x[ok],
            h[ok] / 1000,
            yerr=b[ok] / 1000,
            fmt="o",
            color=INK,
            ms=3,
            capsize=2,
            elinewidth=1,
            zorder=4,
        )
        a.plot(x[~ok], h[~ok] / 1000, "o", mec=GOLD, mfc="white", ms=4)
        r.axhspan(-1, 1, color=PALE, zorder=-1)
        r.axhline(0, color=MUTE, lw=0.7)
        r.set(
            xlim=(0, 1),
            ylim=(-2.25, 2.25),
            yticks=[-2, -1, 0, 1, 2],
            xticks=[0, 0.25, 0.5, 0.75, 1],
            xticklabels=["0", ".25", ".50", ".75", "1"],
        )
        a.set(
            ylim=(-5.95, 0.35),
            xlim=(0, 1),
            xticks=[0, 0.25, 0.5, 0.75, 1],
            xticklabels=[],
        )
        if j:
            r.set_yticklabels([])
            a.set_yticklabels([])
    axs[0, 0].set_ylabel("Mixing H  (kJ/mol)")
    axs[1, 0].set_ylabel("Signed error / scale")
    axs[1, 1].set_xlabel("LiF mole fraction")
    fig.legend(
        handles=lines()
        + [
            Line2D([0], [0], color=INK, marker="o", ms=4, ls="", label="Measured"),
            Line2D(
                [0],
                [0],
                color=GOLD,
                marker="o",
                ms=4,
                mfc="white",
                ls="",
                label="Width unreadable",
            ),
        ],
        loc="upper center",
        ncol=4,
        bbox_to_anchor=(0.5, 1.01),
    )
    done(fig, "enthalpy")


def phase():
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(7.4, 2.96), gridspec_kw={"width_ratios": [1, 1.3]}
    )
    fig.subplots_adjust(wspace=0.33, bottom=0.19)
    u = np.linspace(0.005, 0.995, 260)
    for (x, y), pair, c, k in zip(
        markers(), BINARIES, [BLUE, TEAL, GOLD], ["LiF–NaF", "LiF–KF", "NaF–KF"]
    ):
        a.plot(u, liquidus(edge(u, pair), CENTRAL, ANCHOR), color=c, label=k, lw=1.65)
        a.plot(x, y, "o", ms=3.6, mfc="white", mec=c, mew=1.2)
    a.set(
        xlim=(0, 1),
        ylim=(715, 1320),
        xlabel="Mole fraction of first salt",
        ylabel="Liquidus  (K)",
    )
    a.set_title("Three binary edges")
    a.legend(loc="lower left", fontsize=7.5, handlelength=1.4)
    x, y = markers()[1]
    for j, (m, c, name) in enumerate(
        [
            ("fixed", MUTE, "Original"),
            ("weighted_field", GOLD, "Field only"),
            ("anchored_field", TEAL, "Anchored"),
        ]
    ):
        b.scatter(
            x,
            arr(G[m]["LiK_liquidus"]),
            s=21,
            marker=["s", "^", "o"][j],
            color=c,
            label=name,
            zorder=3,
        )
    b.axhline(0, color=INK, lw=0.8)
    b.set_title("LiF–KF residuals")
    b.set(
        xlim=(0, 1),
        ylim=(-2.6, 13.3),
        xlabel="LiF mole fraction",
        ylabel="Predicted − measured  (K)",
    )
    b.legend(
        ncol=3, loc="upper center", fontsize=7.5, columnspacing=0.8, handletextpad=0.16
    )
    done(fig, "phase_edges")


def paths():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.5, 2.72))
    fig.subplots_adjust(wspace=0.32, bottom=0.19)
    ts = np.linspace(732.9, 1360.0, 141)
    for i, c, k in zip([0, 1, 2], [TEAL, BLUE, GOLD], ["Li", "Na", "K"]):
        z = [reference(float(t), TILT)[0][i] for t in ts]
        a.plot(ts, z, color=c, label=k)
    a.axvline(783.15, color=MUTE, ls=":", lw=1)
    a.set(
        xlabel="Temperature  (K)",
        ylabel="Mean local count",
        ylim=(3, 7.8),
        xticks=[800, 1000, 1200, 1350],
    )
    a.legend(ncol=3, loc="center right", bbox_to_anchor=(1, 0.59))
    a.set_title("Hypothesized populations")
    for i, (t, c) in enumerate([(783.15, BLUE), (1121, TEAL), (1360, GOLD)]):
        n, q = distribution(t, ANCHOR)
        b.bar(n + (i - 1) * 0.23, q[0], width=0.22, color=c, label=str(round(t)) + " K")
    b.set(
        xlabel="Remaining paths per contact",
        ylabel="Probability",
        xticks=n,
        ylim=(0, 0.46),
    )
    b.set_title("Li–F–K contact environment")
    b.legend(loc="upper right", fontsize=7.5)
    done(fig, "counts")


def heat_plot():
    fig, axs = plt.subplots(1, 2, figsize=(7.6, 2.85))
    fig.subplots_adjust(wspace=0.34, bottom=0.19)
    a, b = axs
    q = np.arange(735.0, 1080.0, 3.0)
    cp = np.array([heat(t, ANCHOR) for t in q])
    for ax in axs:
        ax.plot(q, cp, color=TEAL, label="Model", zorder=5)
        ax.set_xlabel("Temperature  (K)")
    a.set_title("Published experiments")
    a.set_ylabel("Specific heat  (J/g/K)")
    for i, (name, t, y) in enumerate(series()):
        k = ["Rudenko", "Rudenko", "Rudenko", "ANL 2020", "ANL 2020", "ANL 2021"][i]
        a.scatter(
            t,
            y,
            color=[MUTE, MUTE, MUTE, GOLD, GOLD, BLUE][i],
            marker=[".", ".", ".", "o", "o", "^"][i],
            s=13,
            alpha=0.84,
            label=k if i in (0, 3, 5) else None,
        )
    a.set(ylim=(1.46, 1.98), xlim=(737, 1000))
    a.legend(ncol=2, loc="upper center", columnspacing=1, handletextpad=0.25)
    b.set_title("Separate evidence by method")
    t, d, y = CALVET.T
    b.plot(t + d / 2, y, "o", ms=3.8, color=GOLD, label="Calvet example")
    b.plot(
        LI_DP[:, 0],
        LI_DP[:, -1],
        "s--",
        lw=1.1,
        ms=4,
        color=BLUE,
        label="Li et al. simulation",
    )
    b.set(xlim=(735, 1030), ylim=(1.74, 1.908), ylabel="Specific heat  (J/g/K)")
    b.legend(fontsize=7.5, loc="upper right")
    done(fig, "cp_evidence")


def heavier():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.65, 2.92))
    fig.subplots_adjust(wspace=0.35, bottom=0.19)
    q = [
        r
        for r in rows("transfer_markers")
        if r["salt"] == "CsF"
        and r["field"] == "1"
        and r["rule"] in ["old", "induction"]
    ]
    for m, c, label in [("old", MUTE, "Historical"), ("induction", TEAL, "Induction")]:
        s = [r for r in q if r["rule"] == m]
        a.plot(
            arr(s, "xLi"),
            arr(s),
            "s" if m == "old" else "o",
            color=c,
            label=label,
            ms=4,
        )
    a.axhline(0, color=INK, lw=0.9)
    a.set_title("LiF–CsF phase errors")
    a.set(
        xlabel="LiF mole fraction",
        ylabel="Liquidus residual  (K)",
        ylim=(-68, 39),
        xlim=(0, 1),
    )
    a.legend(loc="lower left")
    x = np.linspace(0.005, 0.995, 199)
    f = function(4, x, True)
    gain = dict(rules())["induction"][4]
    for t, c in zip((1024.15, 1176.0, 1250.0, 1360.0), [MUTE, BLUE, TEAL, GOLD]):
        g, h = f(t)
        b.plot(x, (g[1] + gain * h[1]) / 1000, label=f"{t:.0f} K", color=c)
    b.axhline(0, lw=0.7, color=INK)
    b.set_title("Induction transfer")
    b.set(
        xlabel="LiF mole fraction",
        ylabel="Mixing H  (kJ/mol)",
        xlim=(0, 1),
        ylim=(-6.2, 2.35),
    )
    b.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, -0.007), fontsize=7.25)
    done(fig, "heavy")


def experiment():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.55, 2.8))
    fig.subplots_adjust(wspace=0.36, bottom=0.2)
    for m, c, name in [
        ("anchored_field", TEAL, "Mixed field"),
        ("anchored_add", GOLD, "Additive"),
        ("anchored_frozen", BLUE, "Frozen"),
    ]:
        z = [
            r
            for r in rows("two_points")
            if r["model"] == m and float(r["T"]) == 1176 and float(r["xLi"]) <= 0.45
        ]
        x = arr(z, "xLi")
        a.plot(
            x,
            arr(z, "central"),
            color=c,
            label=name,
            ls="--" if m == "anchored_frozen" else "-",
        )
        if m == "anchored_field":
            a.fill_between(x, arr(z, "low"), arr(z, "high"), color=PALE, zorder=-2)
    a.axhline(0, color=INK, lw=0.9)
    a.set(
        xlim=(0, 0.45),
        ylim=(-10.0, 248.0),
        xlabel="LiF mole fraction",
        ylabel="Contrast  (J/mol)",
    )
    a.set_title("Two samples at 1176 K")
    a.legend(loc="upper right", fontsize=7.5)
    for dt, c in [(0, TEAL), (1, BLUE), (3, GOLD)]:
        z = [
            r
            for r in rows("pair_budget")
            if float(r["dt"]) == dt and float(r["da"]) == 0
        ]
        b.plot(
            arr(z, "dx") * 100,
            arr(z, "allowed_halfwidth"),
            "-o",
            color=c,
            label="±" + str(dt) + " K",
            ms=4,
        )
    b.axhline(0, color=MUTE, lw=0.85)
    b.set_title("Required measurement precision")
    b.set(
        xlim=(-0.003, 0.206),
        ylim=(-3, 44),
        xlabel="Composition error  (mol % points)",
        ylabel="Allowable half-width  (J/mol)",
    )
    b.legend(loc="upper right", ncol=3, fontsize=7.4, columnspacing=0.8)
    done(fig, "test_design")


def heat_design():
    windows = [r for r in rows("heat_windows") if r["width"] == "40"]
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(7.35, 2.78), gridspec_kw={"width_ratios": [1.25, 1]}
    )
    fig.subplots_adjust(wspace=0.36, bottom=0.2)

    def col(k):
        return np.array([float(r[k]) for r in windows])

    t = col("center")
    a.fill_between(
        t,
        col("screened_low"),
        col("screened_high"),
        color=DUST,
        label="All 263 passing cases",
    )
    for tag, color, label in [
        ("early", GOLD, "Peak ≤ 980 K"),
        ("late", TEAL, "Peak ≥ 1060 K"),
    ]:
        a.fill_between(
            t,
            col(tag + "_low"),
            col(tag + "_high"),
            color=color,
            alpha=0.84,
            label=label,
        )
    a.plot(t, col("central"), c=INK, lw=1.35)
    a.set(
        ylim=(69, 78),
        xlabel="Window center (K)",
        ylabel="Total heat capacity (J mol⁻¹ K⁻¹)",
    )
    a.set_title("Equimolar 40 K averages")
    a.legend(loc="lower left", fontsize=7.2)
    p = [
        r
        for r in rows("peak_design")
        if r["width"] == "40"
        and r["type"] == "difference"
        and float(r["slope_limit"]) == 0
    ][0]
    b.set_title("Hot minus cold average")
    for i, (tag, color) in enumerate([("early", GOLD), ("late", TEAL)]):
        lo, hi = float(p[tag + "_low"]), float(p[tag + "_high"])
        b.plot([lo, hi], [i, i], lw=8, c=color, solid_capstyle="round")
        b.text(
            (lo + hi) / 2,
            i + 0.17,
            f"{lo:+.2f} to {hi:+.2f}",
            ha="center",
            fontsize=8,
            color=color,
        )
    b.axvline(0, c=MUTE, lw=1, ls=":")
    b.set(
        ylim=(-0.45, 1.52),
        yticks=[0, 1],
        yticklabels=["Early", "Late"],
        xlim=(-2.7, 3.6),
        xticks=[-2, -1, 0, 1, 2, 3],
        xlabel="Difference (J mol⁻¹ K⁻¹)",
    )
    done(fig, "peak_windows")


if __name__ == "__main__":
    heat_design()
    paired()
    grid()
    calorimetry()
    phase()
    paths()
    heat_plot()
    heavier()
    experiment()
