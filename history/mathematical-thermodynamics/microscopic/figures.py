"""Publication plots from recomputed free energies and CSV comparisons."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from base import OUT, HERE, TE, COLD, DS, HOT, HS, phase
from contact import Kernel, amplitude, calibrate
from binary import ref_model, liquidus
from orient import fit, model
from fusion_bound import MEAS, ERR, ceiling, base
from budget import inputs, cap
from four import TEMP, W

ink = "#143452"
gray = "#657687"
teal = "#007665"
gold = "#be4e18"
blue = "#386da8"
violet = "#855393"
muted = "#dbe5e8"
paper = "#fafbfc"
plt.rcParams.update(
    {
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": gray,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "legend.fontsize": 8,
        "legend.frameon": False,
        "lines.linewidth": 1.9,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.04,
        "pdf.fonttype": 42,
        "axes.axisbelow": True,
        "axes.grid": False,
    }
)
folder = HERE / "plots"
folder.mkdir(exist_ok=True)
colors = {"inverse": gray, "tree8": blue, "mean": gold, "rotor": teal, "rotor8": violet}
labels = {
    "inverse": "Inverse square",
    "tree8": "Eight neighbors",
    "mean": "Two states + IR",
    "rotor": "Orientation",
    "rotor8": "Orientation, eight",
}
styles = {"inverse": ":", "tree8": "--", "mean": "-", "rotor": "-", "rotor8": "-."}
fns = {name: amplitude(name) for name in ("inverse", "mean", "tree8")}
fns["rotor"] = model(0, *fit(0)[0])[0]
a = calibrate()
eta = 2 * np.arctanh(a) / np.log(4.1 / 3)


def rows(n):
    return np.genfromtxt(
        OUT / (n + ".csv"), delimiter=",", names=True, dtype=None, encoding="utf-8"
    )


def pair(title1, title2, height=3.0, width=(1, 1)):
    fig, axes = plt.subplots(
        1, 2, figsize=(9.45, height), layout="constrained", gridspec_kw={"width_ratios": width}
    )
    for i, (ax, title) in enumerate(zip(axes, [title1, title2])):
        ax.grid(axis="y", color=muted, lw=0.65)
        ax.set_title("AB"[i] + "   " + title, pad=8, loc="left")
        ax.tick_params(length=3, labelsize=8)
    return fig, *axes


def save(fig, name):
    fig.savefig(folder / (name + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)


def line(ax, x, y, n):
    ax.plot(x, y, styles[n], label=labels[n], color=colors[n])


def central():
    fig, left, right = pair(
        "Same hot inputs, different thermal response",
        "All four centers fit the fusion interval",
        3.0,
        (1.25, 1),
    )
    t = np.linspace(TE, 1360.0, 250)
    for n in ["inverse", "tree8", "mean", "rotor"]:
        line(left, t, [fns[n](v)[2] for v in t], n)
    for u, v, q, s in [(884, 1083, COLD, DS), (1176, 1360, HOT, HS)]:
        left.fill_between([u, v], q - s, q + s, color=ink, alpha=0.11)
        left.plot([u, v], [q, q], lw=1.2, color=ink)
    left.set(
        xlabel="Temperature (K)",
        ylabel="Excess heat capacity (J/mol/K)",
        xlim=(720, 1370),
        ylim=(0, 11.4),
    )
    left.legend(loc="upper right", ncol=1, fontsize=7.4)
    z = rows("central")
    vals = rows("stress")
    u = rows("rotors")
    right.axvspan((MEAS - ERR) / 1000, (MEAS + ERR) / 1000, color=teal, alpha=0.1)
    right.axvline(MEAS / 1000, ls="--", color=ink, lw=1)
    right.grid(False)
    names = ["rotor", "mean", "tree8", "inverse"]
    for i, n in enumerate(names):
        y = (u[u["z"] == 0] if n == "rotor" else vals[vals["name"] == n])["anchored_H"] / 1000
        c = z[z["name"] == n]["anchored_H"][0] / 1000
        right.plot([min(y), max(y)], [i, i], color=colors[n], lw=2)
        right.scatter(c, i, color=colors[n], zorder=4, s=36, edgecolor="white", linewidth=0.65)
    right.set(
        yticks=range(4),
        yticklabels=[labels[n] for n in names],
        ylim=(-0.6, 3.84),
        xlabel="FLiNaK fusion enthalpy (kJ/mol)",
    )
    right.text(18.18, 3.52, "18.18 ± 0.63", ha="center", fontsize=8, color=teal)
    save(fig, "overview")


def phases():
    fig, l, r = pair(
        "LiF–KF equilibrium with the pure solids", "Residuals expose the remaining mismatch", 3.1
    )
    x, t = phase(2)
    l.scatter(
        x, t, marker="o", zorder=4, facecolor="white", s=22, edgecolor=ink, label="Ten markers"
    )
    r.axhline(0, color=ink, lw=0.8)
    grid = np.r_[
        np.linspace(0.01, 0.50, 65), np.linspace(0.501, 0.53, 20), np.linspace(0.535, 0.99, 65)
    ]
    for n, f, c, ls, tag in [
        ("prev", ref_model("inverse"), gray, ":", "Previous"),
        ("rotor", Kernel(fns["rotor"], a), teal, "-", "Orientation"),
        ("mean", Kernel(fns["mean"], a), gold, "--", "Two states + IR"),
    ]:
        l.plot(grid, [liquidus(f, q) for q in grid], ls, color=c, label=tag)
        err = np.array([liquidus(f, q) for q in x]) - t
        r.plot(x, err, ls, color=c, lw=1.4, marker="o", ms=3, label=tag)
    l.set(ylabel="Liquidus temperature (K)", ylim=(710, 1175))
    l.legend(fontsize=7.5, loc="lower left")
    r.set(ylabel="Predicted minus marker (K)", ylim=(-14, 14))
    for ax in (l, r):
        ax.set(xlabel="Mole fraction LiF", xlim=(0, 1))
    save(fig, "phase")
    fig, l, r = pair("Residuals against hot mixing data", "Independent 1121 K series", 2.95)
    for ax in (l, r):
        ax.axhline(0, lw=0.8, color=ink)
    u = rows("rotor_points")
    for temp, c, mark in [(1176, teal, "o"), (1360, gold, "s"), (1121, blue, "o")]:
        z = u[(u["name"] == "rotor") & (u["property"] == "H") & (u["T"] == temp)]
        target = l if temp != 1121 else r
        target.errorbar(
            z["xLi"],
            z["difference"],
            yerr=z["uncertainty"],
            fmt=mark,
            label=f"{temp} K",
            color=c,
            ms=4,
            capsize=2,
            elinewidth=0.9,
        )
    l.legend(ncol=2, loc="lower center")
    l.set_ylim(-325, 260)
    for ax in (l, r):
        ax.set(xlim=(0, 1), xlabel="Mole fraction LiF", ylabel="Enthalpy residual (J/mol)")
    save(fig, "mixing")


def bounds():
    fig, l, r = pair(
        "Induction alone gives too little heat", "Entropy budget for equimolar LiF–KF", 3.05
    )
    data = rows("induction")
    x = np.arange(4)
    for i, (salt, label, c) in enumerate([("K", "LiF–KF", teal), ("Na", "LiF–NaF", gold)]):
        obs = data[data["partner"] == salt]["hot"]
        l.bar(
            x + (i - 0.5) * 0.32, obs / (HOT if i == 0 else 2.085), width=0.31, color=c, label=label
        )
    l.set_xticks(x, ["Compact", "Planar", "Wide", "Extreme"])
    l.set(ylabel="Fraction of central hot interval slope", ylim=(0, 0.21))
    l.legend(loc="upper left")
    t = np.linspace(0.0, 90.0, 361)
    bar, u, M, v, tb, gb = inputs("K")
    for cold, c, tag in [
        (0.0, gray, "Hot only"),
        (COLD - DS, blue, "Lower cool value"),
        (COLD, teal, "Central cool value"),
    ]:
        val = np.array([cap(bar, u, M, v, np.cos(np.deg2rad(d)), HOT, cold)[0] for d in t])
        r.plot(t, val, color=c, label=tag)
    r.axhline(0.737, ls="--", lw=1.0, color=gold)
    r.axvline(60, ls=":", lw=1, color=ink)
    r.text(2, 0.63, "Required 0.737", color=gold, fontsize=8)
    r.set(
        xlim=(0, 90),
        ylim=(0, 1.75),
        xlabel="Minimum neighbor angle (degrees)",
        ylabel="Entropy bound (J/mol/K)",
    )
    r.legend(fontsize=7.4, loc="lower left")
    save(fig, "bounds")


def fusion():
    fig, l, r = pair(
        "What convexity would require", "Which response changes curvature?", 3.25, (1.14, 1)
    )
    v = base(eta)
    cold = np.linspace(5, 9.1, 120)
    l.axhspan((MEAS - ERR) / 1000, (MEAS + ERR) / 1000, color=teal, alpha=0.1)
    l.axvspan(COLD - DS, COLD + DS, color=ink, alpha=0.06)
    l.axvline(COLD, ls=":", color=gray, lw=1)
    l.plot(cold, ceiling("pooled", cold, geometry=v) / 1000, color=ink, label="Convex ceiling")
    l.text(7.78, 16.55, "Convex region", color=ink, fontsize=8)
    l.text(5.12, 18.63, "Fusion data", color=teal, fontsize=8)
    data = rows("central")
    for n in ("inverse", "tree8", "mean", "rotor"):
        y = data[data["name"] == n]
        l.scatter(
            y["pooled"],
            y["anchored_H"] / 1000,
            color=colors[n],
            s=32,
            edgecolor="white",
            lw=0.6,
            zorder=5,
        )
    l.set(
        xlim=(5, 9.1),
        ylim=(16.3, 19.05),
        xlabel="884–1083 K excess slope (J/mol/K)",
        ylabel="Fusion enthalpy (kJ/mol)",
    )
    t = np.linspace(1360.0, TE, 190)
    for n in ["inverse", "tree8", "mean", "rotor"]:
        line(r, 1000 / t, t * t * np.array([fns[n](v)[2] for v in t]) / 1.0e6, n)
    r.set(
        xlabel="1000 / temperature (1/K)",
        ylabel="T² × excess heat capacity (MJ K/mol)",
        ylim=(1.75, 11.4),
    )
    r.legend(ncol=2, fontsize=7.2, loc="upper left")
    save(fig, "ceiling")


def grouping():
    fig, l, r = pair(
        "Competing models on the hot input grid", "A four-temperature measurement", 3.0, (1, 1.13)
    )
    v = rows("four_values")
    tags = ["rotor", "rotor8", "tree8", "mean", "graph8"]
    for i, n in enumerate(tags):
        y = v[v["model"] == n]
        center = y[(y["i"] == 10) & (y["j"] == 10)]["value"]
        c = colors.get(n, ink)
        l.plot([y["value"].min(), y["value"].max()], [i, i], c=c)
        l.scatter(center, i, s=35, c=c, zorder=4, edgecolor="white", lw=0.65)
    l.grid(False)
    l.set(
        yticks=range(len(tags)),
        yticklabels=[labels.get(n, "Eight + 2 IR") for n in tags],
        xlabel="Contrast (J/mol)",
        ylim=(-0.6, 4.5),
    )
    l.axvspan(43, 62, color=teal, alpha=0.09)
    r.axhline(0, color=ink, lw=0.8)
    r.bar(TEMP, W, width=68, color=[teal if y > 0 else gold for y in W])
    for t, q, k in zip(TEMP, W, [32, -95, 115, -52]):
        r.text(t, q + np.sign(q) * 0.046, f"{k}/294", ha="center", va="center", fontsize=8)
    r.set(
        xticks=TEMP,
        ylim=(-0.465, 0.52),
        xlabel="Temperature (K)",
        ylabel="Weight on molar enthalpy",
    )
    save(fig, "four")


def transfer():
    fig, l, r = pair(
        "Heat capacity by LiF partner", "The liquidus response depends on the salt", 3.05
    )
    a = rows("alkali_points")
    for partner, c in [("KF", blue), ("RbF", teal), ("CsF", gold)]:
        v = a[(a["thermal"] == "tree8") & (a["rule"] == "induction") & (a["partner"] == partner)]
        l.errorbar(
            v["xLi"],
            v["diff"],
            yerr=v["scale"],
            color=c,
            fmt="o",
            ms=4,
            capsize=2,
            linewidth=1.0,
            label=partner,
        )
    l.axhline(0, lw=0.9, color=ink)
    l.legend(ncol=3, loc="lower left")
    l.set(
        xlabel="Mole fraction LiF",
        ylabel="Heat capacity residual (J/mol/K)",
        xlim=(0.1, 0.9),
        ylim=(-22, 22),
    )
    b = rows("heavy_scores")
    tags = ["Historical", "New shape", "New heat", "Both"]
    for i, (partner, c) in enumerate([("RbF", teal), ("CsF", gold)]):
        v = b[b["partner"] == partner]
        y = np.r_[
            v[v["name"] == "old"]["rms"],
            v[(v["name"] == "tree8") & (v["rule"] == "induction")]["rms"],
        ]
        r.bar(np.arange(4) + (i - 0.5) * 0.36, y, width=0.34, color=c, label=partner)
    r.set(xticks=range(4), xticklabels=tags, ylabel="Liquidus RMS (K)", ylim=(0, 56))
    r.legend(ncol=2)
    save(fig, "heavy")


if __name__ == "__main__":
    central()
    phases()
    bounds()
    fusion()
    grouping()
    transfer()


def ternary_plot():
    from motif import Motif, MAIN, ETA
    from base import p, save as export

    fig, l, r = pair(
        "Calculated liquidus near the eutectic",
        "Differences from seven database values",
        3.0,
        (1.05, 1),
    )
    m = Motif(fns["mean"], ETA, MAIN)
    m.tune()
    records = []
    for n, c, ls, title in [
        ("pair", gray, ":", "Binary terms"),
        ("motif", gold, "-", "One entropy term"),
        ("full", teal, "--", "Three coefficients"),
    ]:
        from ternary import Mixture

        obj = m if n == "motif" else Mixture(fns["mean"], ETA)

        def liquid(x):
            return obj.liquidus(x, n != "pair")

        xs = np.linspace(0.425, 0.505, 101)
        ts = np.array([liquid([q, 0.115, 0.885 - q]) for q in xs])
        l.plot(xs, ts, ls, lw=1.8, c=c, label=title)
        vals = np.array([liquid(np.array(row[1:4]) / 100) for row in p.f.ROWS[2:]])
        diff = vals - np.array([row[-1] for row in p.f.ROWS[2:]])
        records.extend([n, *row, y, e] for row, y, e in zip(p.f.ROWS[2:], vals, diff))
        r.plot(range(7), diff, ls, marker="o", ms=4, lw=1.5, c=c)
    export(
        "database_comparison",
        "case group pctLi pctNa pctK calculation_K model_K difference_K",
        records,
    )
    l.scatter(0.465, 732.9, s=28, edgecolor=ink, facecolor="white", zorder=5)
    l.set(xlabel="Mole fraction LiF at 11.5 mol% NaF", ylabel="Liquidus (K)", ylim=(729.0, 802.0))
    l.legend(fontsize=7.1, loc="upper center")
    r.axhline(0.0, lw=0.8, color=ink)
    r.set(
        xticks=range(7),
        xticklabels=[row[0] for row in p.f.ROWS[2:]],
        xlabel="Round-robin assay number",
        ylabel="Model minus database (K)",
    )
    save(fig, "ternary")


if __name__ == "__main__":
    ternary_plot()
