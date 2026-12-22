"""Original figures for the manuscript and supporting information."""

import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
import pandas as pd
from analysis import OUT, D, LIQUIDS, R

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
d = pd.read_csv(OUT / "states.csv", dtype={"id": str}).query("source!='SP_ref49'")
v = pd.read_csv(OUT / "profiles.csv")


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


def sodium():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.9))
    fig.subplots_adjust(
        left=0.115, right=0.973, bottom=0.165, top=0.94, wspace=0.35, hspace=0.47
    )
    paths = pd.read_csv(OUT / "profiles24.csv")
    w = pd.read_csv(OUT / "limits24.csv", dtype={"id": str})
    for col, k in enumerate(["NR-F", "NC-F"]):
        a, b = axes[:, col]
        c = LIQUIDS[k]["x_e"]
        z = v[(v.system == k) & (v.x >= c)]
        r = paths[paths.system == k]
        for ax in [a, b]:
            ax.set_xlim(c - 0.012, 1.004)
            ax.axhline(0, color="#556d81", lw=0.8)
        for ax, y, ymin in [
            (a, z.delta_Gamma / z.x, r.delta_Gamma / r.x),
            (b, -R * z.partial, -R * r.q),
        ]:
            ax.plot(z.x, y, color=ink, label="Molecular model")
            ax.plot(r.x, ymin, color=green, ls="--", label="Least variation")
        for sign, color in [(1, green), (-1, red)]:
            a.fill_between(
                z.x,
                0,
                z.delta_Gamma / z.x,
                where=sign * z.delta_Gamma > 0,
                interpolate=True,
                color=color,
                alpha=0.13,
            )
        ids = ["O6"] if not col else ["57", "68", "55"]
        # Only the limiting endpoint of the interval is plotted.
        for row in w[(w.system == k) & w.id.isin(ids)].itertuples():
            lower = row.id == "68"
            y = row.entropy
            b.scatter(row.x, y, marker="^" if lower else "v", color=red, s=38, zorder=5)
        b.set_ylim((-0.99, 0.085) if not col else (-0.35, 0.53))
        setup(
            a,
            ("A   NaF–RbF" if not col else "B   NaF–CsF"),
            "NaF mole fraction",
            r"$\Delta\Gamma\,/\,x_{\mathrm{NaF}}$",
        )
        setup(
            b,
            ("C   NaF–RbF" if not col else "D   NaF–CsF"),
            "NaF mole fraction",
            r"$\delta\bar{S}_{\mathrm{NaF}}^{\mathrm{E}}$  (J mol$^{-1}$ K$^{-1}$)",
        )
    handles, labels = axes[0, 0].get_legend_handles_labels()
    handles.append(mpl.lines.Line2D([], [], color=red, ls="", marker="v"))
    fig.legend(
        handles, labels + ["Entropy bound"], ncol=3, loc="lower center", frameon=False
    )
    save(fig, "figure1")


def curves():
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.55), layout="constrained")
    for col, k in enumerate(["NR-F", "NC-F"]):
        a, b = axes[:, col]
        q = v[v.system == k]
        z = d[d.system == k]
        h = LIQUIDS[k]["x_e"]
        a.plot(q.x, q.zero, ls="--", color=violet, label="Reference")
        a.plot(q.x, q["T"], color=green, label="Corrected")
        a.set_xlim((0.255, 0.51) if not col else (0.375, 0.678))
        a.set_ylim((925, 1080) if not col else (965, 1180))
        if not col:
            a.errorbar(
                0.27, 948.15, yerr=10, fmt="D", color=red, ms=4, capsize=3, zorder=6
            )
        b.axhline(0, color=ink, lw=0.85)
        b.plot(q.x, q.dT, color=green)
        b.set_xlim(0, 1)
        b.axvline(h, color=ink, ls=":", lw=1.0)
        b.set_ylim((-17, 41) if not col else (-38, 38))
        styles = (
            [
                ("SP_ref24", "Holm"),
                ("ORNL_filled", "ORNL filled"),
                ("ORNL_open", "ORNL open"),
            ]
            if not col
            else [
                ("Lipkina", "Lipkina"),
                ("Deadmore", "Deadmore"),
            ]
        )
        for (s, label), sym, clr in zip(styles, ["o", "^", "s"], [ink, red, violet]):
            m = z[z.source == s]
            for ax, y in [(a, m.observed), (b, m.observed - m.strain)]:
                ax.scatter(
                    m.x,
                    y,
                    marker=sym,
                    s=22,
                    linewidth=1,
                    edgecolors=clr,
                    facecolors="white",
                    label=label,
                    zorder=4,
                )
        offsets = (
            {"O6": (-24, 13), "O5": (-16, 12)}
            if not col
            else {"57": (-6, 12), "69": (12, -1), "68": (10, -9), "55": (6, 6)}
        )
        for ident, offset in offsets.items():
            pt = z.set_index("id").loc[ident]
            a.annotate(
                ident,
                (pt.x, pt.observed),
                xytext=offset,
                textcoords="offset points",
                fontsize=9,
                weight="bold",
                arrowprops=dict(arrowstyle="-", lw=0.7, color=ink, shrinkB=4),
                zorder=7,
            )
        if col:
            ins = a.inset_axes([0.13, 0.75, 0.39, 0.16])
            low = z.set_index("id").loc["57", "observed"] - 24
            high = z.set_index("id").loc["69", "observed"] + 24
            ins.set(
                xlim=(1009, 1018),
                ylim=(0, 3),
                xticks=[1010, 1014, 1018],
                yticks=[1, 2],
                yticklabels=["69", "57"],
            )
            ins.tick_params(labelsize=8, pad=1, length=2)
            ins.axvspan(low, high, color="#f1c25b", alpha=0.6)
            ins.hlines([1, 2], [1009, low], [high, 1018], color=[red, ink], lw=2.3)
            ins.set_title("Temperature (K)", fontsize=8, pad=1)
        setup(
            a,
            ("A   NaF–RbF" if not col else "B   NaF–CsF"),
            "NaF mole fraction",
            "Liquidus (K)",
        )
        setup(
            b,
            ("C   NaF–RbF" if not col else "D   NaF–CsF"),
            "NaF mole fraction",
            "Shift from reference (K)",
        )
        b.legend(
            loc="lower center",
            bbox_to_anchor=(0.5, -0.48),
            ncol=3,
            fontsize=8.5,
            columnspacing=0.55,
            handletextpad=0.08,
            frameon=False,
        )
    save(fig, "figure2")


def errors():
    scores = pd.read_csv(OUT / "panel_scores.csv").query("panel=='primary'")
    ranges = scores.query("name=='FTsalt'").set_index("group")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.25))
    order = list(LIQUIDS) + ["all"]
    y = np.arange(6)
    for j, (ax, fld, title) in enumerate(
        zip(axes, ["rms", "worst"], ["A   RMS error", "B   Largest absolute error"])
    ):
        for dy, sym, name, label, clr in [
            (-0.21, "o", "T", "Corrected", green),
            (0, "s", "FTsalt", "FTsalt diagrams", red),
            (0.21, "^", "SP", "Sangster–Pelton", ink),
        ]:
            r = scores[scores.name == name].set_index("group").loc[order]
            if name == "FTsalt":
                q = ranges.loc[order]
                ax.hlines(y, q[fld + "_min"], q[fld + "_max"], color=clr, lw=1.25)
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
        ax.axvline(10, color="#a0acb1", ls=":", lw=1)
        ax.axhline(4.5, color="#a0acb1", lw=0.8)
        ax.set_xlim(0, [25, 45][j])
        setup(ax, title, "Error (K)", "")
        ax.grid(False, axis="y")
        ax.grid(True, axis="x", color="#e2e9ed", lw=0.6)
    fig.subplots_adjust(left=0.135, right=0.97, top=0.88, bottom=0.27, wspace=0.11)
    fig.legend(
        *axes[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False
    )
    save(fig, "figureS2")


def overview():
    fig, axes = plt.subplots(3, 2, figsize=(7, 7.3), layout="constrained")
    for i, (k, p) in enumerate(LIQUIDS.items()):
        ax = axes.flat[i]
        r = v[v.system == k]
        q = d[d.system == k]
        ax.plot(r.x, r["T"], color=green)
        ax.scatter(q.x, q.observed, s=10, fc="white", ec=ink, lw=0.8, zorder=5)
        setup(
            ax,
            "ABCDE"[i] + "   " + "–".join(p["salts"]),
            p["salts"][0] + " mole fraction",
            "Liquidus (K)",
        )
        ax.set_xlim(0, 1)
    ax = axes.flat[5]
    q = pd.read_csv(D / "inputs/predictions.csv").query(
        "panel=='extra' and name=='frozen'"
    )
    r = v[v.system == "NC-F"]
    ax.plot(r.x, r["T"], color=green)
    ax.scatter(q.x, q.observed, fc="white", ec=red, s=17)
    setup(ax, "F   Additional NaF–CsF series", "NaF mole fraction", "Liquidus (K)")
    ax.set_xlim(0, 1)
    for axis, point, offset in [
        (axes.flat[3], d.loc[d.id == "68"].iloc[0], (15, -16)),
        (ax, q.loc[q.id == "S07"].iloc[0], (-37, 8)),
    ]:
        axis.set_ylim(850, 1300)
        axis.annotate(
            point.id,
            (point.x, point.observed),
            xytext=offset,
            textcoords="offset points",
            fontsize=9,
            weight="bold",
            arrowprops=dict(arrowstyle="-", lw=0.8, color=ink, shrinkB=4),
            zorder=7,
        )
    save(fig, "figureS1")


def source_effects():
    fig, ax = plt.subplots(figsize=(7, 3.26), layout="constrained")
    sets = pd.read_csv(OUT / "source_profiles.csv")
    ax.axhline(0, color="#586b7a", lw=0.75)
    for name, clr, ls, label in [
        ("original", ink, "-", "Published temperatures"),
        ("one", red, "--", "Lipkina −4 K"),
        ("both", green, "-.", "Lipkina −5 K, Deadmore +5 K"),
    ]:
        a = sets[sets["case"] == name]
        ax.plot(a.x, a.entropy, color=clr, label=label, ls=ls, lw=2)
    ax.set(xlim=(0.23, 1.01), ylim=(-0.2, 0.17), xticks=np.arange(0.3, 1.01, 0.1))
    ax.set_xlabel("NaF mole fraction")
    ax.set_ylabel(
        r"$\delta\bar{S}_{\mathrm{NaF}}^{\mathrm{E}}$  (J mol$^{-1}$ K$^{-1}$)"
    )
    ax.grid(axis="y", color="#e2e9ed", lw=0.65)
    ax.set_axisbelow(True)
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.01),
        ncol=3,
        frameon=False,
        fontsize=9,
        columnspacing=1.1,
        handletextpad=0.45,
        borderaxespad=0,
    )
    for label in ["57", "68", "55", "64"]:
        k = sets[(sets["case"] == "original") & (sets["point"] == label)].iloc[0]
        ax.annotate(
            label,
            (k.x, k.entropy),
            xytext=(0, 6 if label == "68" else -13),
            textcoords="offset points",
            ha="center",
            fontsize=9,
        )
        ax.plot(k.x, k.entropy, "o", ms=4, color=ink, zorder=5)
    save(fig, "figure4")


def partial_heats():
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.25))
    fig.subplots_adjust(wspace=0.38, left=0.105, bottom=0.2, right=0.99, top=0.75)
    table = pd.read_csv(OUT / "partial_heat_profiles.csv")
    for ax, key, title in zip(axes, ["NaF", "CsF"], ["A   NaF", "B   CsF"]):
        setup(
            ax,
            title,
            "NaF mole fraction",
            r"$\delta\bar h_{\rm " + key + r"}$  (J mol$^{-1}$)",
        )
        ax.axhline(0, color="#586b7a", lw=0.75)
        for case, label, clr, ls in [
            ("heat_S12", "Original interpolation", ink, "-"),
            ("heat_3", "Three reversals", green, "--"),
            ("heat_5", "Five reversals", red, "-."),
        ]:
            t = table[table["case"] == case]
            ax.plot(t.x, t[key], color=clr, ls=ls, label=label, lw=1.9)
        ax.set_xlim(0.23, 1.01)
        ax.set_xticks([0.3, 0.5, 0.7, 0.9, 1.0])
    axes[0].set_ylim(-170, 170)
    axes[1].set_ylim(-420, 1330)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper center",
        bbox_to_anchor=(0.53, 1.04),
        ncol=3,
        frameon=False,
        fontsize=9.5,
        columnspacing=1.6,
    )
    save(fig, "figure3")


if __name__ == "__main__":
    source_effects()
    partial_heats()
    sodium()
    curves()
    errors()
    overview()
