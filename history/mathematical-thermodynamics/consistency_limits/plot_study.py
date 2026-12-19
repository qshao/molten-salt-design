"""Reproducible vector exhibits for the report."""

import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from base27 import read, data, OUT, LK
from phase import edge
from cages import GATES, geometry, response
from shape_tests import binary
from caloric_bound import necessary
from finite_levels import floor
from imbalance import force, crossings
from transfer_tests import experiments
from transfer_laws import surface
from motif_check import MASS_N

INK = "#17334B"
TEAL = "#00796B"
RUST = "#BE5025"
GOLD = "#CF8B29"
GRAY = "#536E81"
LIGHT = "#DCE7EA"
BLUE = "#4469AA"
COL = dict(fixed=GRAY, add=GOLD, pair=BLUE, trace=TEAL, dipole=RUST)
TITLE = dict(fixed="Fixed", add="Additive", pair="Pair", trace="Trace", dipole="Dipole")
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.4,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": LIGHT,
        "axes.titleweight": "bold",
        "axes.titlesize": 10.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "axes.axisbelow": True,
        "xtick.color": GRAY,
        "ytick.color": GRAY,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "lines.linewidth": 1.8,
        "legend.frameon": False,
        "legend.fontsize": 8.3,
        "pdf.fonttype": 42,
    }
)


def sub(n=2, h=2.92, **kw):
    fig, axs = plt.subplots(1, n, figsize=(7.5, h), layout="constrained", **kw)
    for ax in np.ravel(axs):
        ax.grid(axis="y", lw=0.6, color=LIGHT)
    return fig, axs


def finish(fig, name):
    fig.savefig(OUT / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def rows(file, **filters):
    return [q for q in read(file) if all(q[k] == str(v) for k, v in filters.items())]


def col(records, *keys):
    return [np.array([float(v[k]) for v in records]) for k in keys]


def overview():
    fig, (a, b) = sub(h=2.65, width_ratios=[1.22, 1])
    for k in ["fixed", "add", "pair", "dipole", "trace"]:
        d = rows("cages_detail", gate=k)
        m, w = col(d, "max", "rms")
        y = np.sort(m)
        a.plot(
            np.arange(1, 442) / 4.41,
            y,
            color=COL[k],
            label=TITLE[k],
            lw=2 if k == "trace" else 1.5,
        )
    a.axhline(2, color=INK, lw=0.8, ls="--")
    a.set(
        xlim=(0, 100),
        ylim=(1.3, 3.1),
        xlabel="Ordered scenarios  (%)",
        ylabel="Largest absolute error  (scales)",
    )
    a.set_title("A   Worst error across 441 scenarios", loc="left")
    a.legend(ncol=2, loc="upper left", columnspacing=1)
    tags = ["fixed", "add", "pair", "dipole", "trace"]
    b.set_title("B   Balanced performance", loc="left")
    b.grid(False)
    for i, k in enumerate(tags):
        r = rows("cages", gate=k)[0]
        v = int(r["pass"])
        b.barh(i, 441, color="#EBF0F1", height=0.6)
        b.barh(i, v, color=COL[k], height=0.6)
        b.text(v + 9, i, str(v), va="center", weight="bold", size=9)
    b.set(
        yticks=range(len(tags)),
        yticklabels=[TITLE[k] for k in tags],
        xlim=(0, 441),
        xticks=[0, 100, 200, 300, 441],
        xlabel="Cases meeting all three criteria",
    )
    finish(fig, "overview")


def figure():
    fig, axes = sub(3, 2.75, sharey=True)
    for a, (t, (x, y, b)) in zip(axes, data().items()):
        q = rows("cage_profiles", gate="trace", T=float(t))
        u, h = col(q, "xLi", "H")
        a.plot(u, h / 1000, color=TEAL)
        a.errorbar(
            x, y / 1000, yerr=b / 1000, fmt="o", color=INK, ms=3.4, lw=1.0, capsize=2
        )
        ok = np.array([int(v["recovered"]) for v in rows("figure", T=t)]).astype(bool)
        if np.any(ok):
            a.scatter(
                x[ok],
                y[ok] / 1000,
                s=71,
                edgecolor=RUST,
                facecolor="none",
                zorder=5,
                lw=1.4,
            )
        a.set_title(f"{t} K   /   {len(x)} points", loc="left")
        a.set(
            xlim=(0, 1),
            xlabel="LiF mole fraction",
            xticks=[0, 0.25, 0.5, 0.75, 1],
            xticklabels=["0", ".25", ".50", ".75", "1"],
        )
    axes[0].set_ylabel("Mixing enthalpy  (kJ/mol)")
    finish(fig, "bars")


def envelopes():
    fig, (a, b) = sub(h=2.85)
    xs = np.linspace(0.75, 1.65, 100)
    v = np.stack([necessary(s, s, s) for s in xs])
    for k, c, name in [
        (3, TEAL, "Early minimum"),
        (4, BLUE, "Late maximum"),
        (5, RUST, "Center maximum"),
    ]:
        a.plot(xs, v[:, k], color=c, label=name)
    a.axvline(1, color=GRAY, lw=0.8, ls="--")
    a.set_title("A   Required excess heat", loc="left")
    a.set(
        xlabel="Multiplier on reported widths",
        ylim=(-1, 27),
        ylabel="Interval mean  (J/mol/K)",
    )
    a.legend(loc="upper left", frameon=False, fontsize=8)
    for loss, guard, c, tag in [
        (0, (0.0, 0.0, 0.0), TEAL, "Convex enthalpy"),
        (100000, (0.00035, 3.0, 2.0), RUST, "Relaxed shape and reading"),
    ]:
        vals = [floor(*necessary(s, s, s, loss=loss, guard=guard)[3:5])[1] for s in xs]
        b.plot(xs, vals, color=c, label=tag)
    b.axvline(1, color=GRAY, lw=0.8, ls="--")
    b.scatter([1, 1.5], [214.4443, 12.8685], color=TEAL, s=21)
    b.text(1.03, 220, "214", color=TEAL, weight="bold")
    b.text(1.37, 13, "12.9", color=TEAL, weight="bold")
    b.set_title("B   Independent positive contributions", loc="left")
    b.set(
        xlabel="Multiplier on reported widths",
        ylabel="Minimum span  (kJ/mol of domains)",
        ylim=(-5, 350),
    )
    b.legend(loc="upper right", handlelength=1.4)
    finish(fig, "limits")


def channels():
    fig, (a, b) = sub(h=2.66)
    x = np.linspace(0.0, 1.0, 251)
    p = geometry(edge(x, LK))[0]
    for tag in ("fixed", "add", "pair", "trace", "dipole"):
        r = response(p, 1176.0, GATES[tag])[0]
        a.plot(
            x, r, label=TITLE[tag], color=COL[tag], lw=2.2 if tag == "trace" else 1.5
        )
    a.legend(ncol=2, loc="lower center", columnspacing=1)
    a.set(
        xlim=(0, 1),
        xlabel="LiF mole fraction",
        ylabel="Relative field",
        ylim=(0.40, 1.11),
    )
    a.set_title("A   Local screening at 1176 K", loc="left")
    for k, c, tag in [("add", GOLD, "Additive"), ("trace", TEAL, "Trace")]:
        d = rows("cages_points", gate=k)
        u = np.arange(1, 31) + (0.13 if k == "trace" else -0.13)
        v, low, h = col(d, "central", "min", "max")
        b.vlines(u, low, h, color=c, lw=1.1, alpha=0.8)
        b.scatter(u, v, s=9, c=c, label=tag)
    for y in [-2, 2]:
        b.axhline(y, color=RUST, lw=0.8, ls="--")
    for x in [9.5, 16.5, 25.5]:
        b.axvline(x, color=LIGHT, lw=0.8)
    b.set(
        xlim=(0, 31),
        ylim=(-2.72, 2.72),
        xticks=[5, 13, 21, 28],
        xticklabels=["1121", "1176", "1360", "Other"],
        xlabel="Enthalpy series (K) and other tests",
        ylabel="Signed error  (scales)",
    )
    b.set_title("B   Central values and full ranges", loc="left")
    b.legend(
        loc="upper right",
        ncol=2,
        frameon=True,
        edgecolor="none",
        fontsize=7.7,
        handlelength=1,
        columnspacing=0.8,
    )
    finish(fig, "channels")


def shape():
    fig, (a, b) = sub(h=2.8)
    for t, c in [(733, BLUE), (900, INK), (1121, TEAL), (1360, RUST)]:
        u, y = col(rows("cage_profiles", gate="trace", T=float(t)), "xLi", "C_excess")
        a.plot(u, y, c=c, label=str(t) + " K")
    a.set_title("A   Excess heat across composition", loc="left")
    a.set(
        xlabel="LiF mole fraction",
        ylabel="Excess heat capacity  (J/mol/K)",
        xlim=(0, 1),
        ylim=(0, 11),
    )
    a.legend(ncol=2, loc="upper center")
    t = np.linspace(732.9, 1360.0, 251)
    for x, c in [(0.5, TEAL), (0.0971, RUST)]:
        z = np.array([binary(edge(x, LK), u, GATES["trace"])[1].ravel() for u in t])
        b.fill_between(t, z.min(axis=1), z.max(axis=1), color=c, alpha=0.16)
        b.plot(t, z[:, 220], color=c, label=f"{x * 100:g} mol% LiF")
    b.set_title("B   Uncertainty in peak location", loc="left")
    b.set(
        xlabel="Temperature  (K)",
        xlim=(732.9, 1360),
        ylabel="Excess heat capacity  (J/mol/K)",
        ylim=(0, 14),
    )
    b.legend(loc="upper right")
    finish(fig, "profiles")


def counts():
    fig, axes = sub(3, h=2.75, sharey=True)
    cmap = ListedColormap([TEAL, "#CBDADB", GOLD, RUST])
    for ax, name in zip(axes, ("add", "trace", "dipole")):
        r = rows("cages_detail", gate=name)
        a, b, n, i, j = col(r, "group_max", "max", "above1p5", "i", "j")
        s = np.zeros((21, 21))
        s[j.astype(int), i.astype(int)] = np.select(
            [b > 2, n > 1, a > 1], [3, 2, 1], default=0
        )
        ax.grid(False)
        ax.imshow(s, origin="lower", cmap=cmap, vmin=0, vmax=3, interpolation="none")
        ax.set_title(f"{TITLE[name]}    {int(sum(s.ravel() == 0))} pass", loc="left")
        ax.set(
            xticks=[0, 10, 20],
            yticks=[0, 10, 20],
            xticklabels=["−1", "0", "+1"],
            yticklabels=["−1", "0", "+1"],
            xlabel="1176 K shift  (scales)",
        )
        ax.plot(10, 10, "+", color="white", ms=9, mew=1.6)
    axes[0].set_ylabel("1360 K shift  (scales)")
    finish(fig, "grid")


def transfer():
    fig, axes = sub(h=3.08, sharey=True)
    for j, a in zip((3, 4), axes):
        z = np.linspace(0.035, 0.965, 251)
        for key, tag, c, title in [
            ("old", "base", GRAY, "1987"),
            ("trace", "base", GOLD, "Direct transfer"),
            ("trace", "supply_local", TEAL, "Entropy change"),
        ]:
            t, _ = crossings(force(j, key, z, tag))
            a.plot(
                z, t, color=c, label=title, lw=1.85, ls="--" if key == "old" else "-"
            )
        x, t, lab, sets = experiments(j)
        sel = sets["historic"]
        a.scatter(
            x[sel],
            t[sel],
            s=21,
            c=INK,
            edgecolor="white",
            lw=0.55,
            zorder=5,
            label="Historical markers",
        )
        if j == 4:
            a.errorbar(
                x[~sel],
                t[~sel],
                yerr=2.5,
                color=RUST,
                fmt="D",
                ms=4,
                lw=1.2,
                capsize=2,
                label="Lipkina",
                zorder=5,
            )
        a.set(xlabel="LiF mole fraction", xlim=(0, 1), ylim=(715, 1180))
        a.set_title("A   LiF–RbF" if j == 3 else "B   LiF–CsF", loc="left")
    axes[0].set_ylabel("Liquidus  (K)")
    axes[0].legend(loc="upper center", fontsize=7.2)
    axes[1].legend(loc="upper center", fontsize=7.2)
    finish(fig, "transfer")


def contact():
    fig, (a, b) = sub(h=2.9)
    gap = rows("contact_gaps", j=3, key="trace")
    u, y, z = col(gap, "offset", "left_min", "right_min")
    v = u <= 4.0
    a.axhline(0, c=INK, lw=0.9, ls="--")
    a.plot(u[v], y[v], color=TEAL, marker="o", ms=4, label="Left tangent")
    a.plot(u[v], z[v], color=RUST, marker="o", ms=4, label="Right tangent")
    a.set_title("A   Two necessary stability tests", loc="left")
    a.set(
        xlabel="Outward shift per junction  (K)", ylabel="Minimum tangent gap  (J/mol)"
    )
    a.legend(loc="upper center", bbox_to_anchor=(0.45, 0.98))
    for k, c in [(0, RUST), (2, TEAL)]:
        u, v = col(rows("inverse_path", j=3, key="trace", offset=k), "xLi", "min_rel")
        b.plot(u, v, c=c, label=f"{k} K shift")
    b.axhline(0, c=INK, lw=0.9, ls="--")
    b.set(
        xlabel="LiF mole fraction",
        xlim=(0.425, 0.48),
        ylabel="Minimum relative curvature",
    )
    b.set_title("B   Reconstructed liquid between contacts", loc="left", fontsize=9.7)
    b.legend(loc="lower right")
    finish(fig, "contacts")


def heat():
    fig, (a, b) = sub(h=3.0, width_ratios=[1.3, 1])
    t, c = col(rows("cage_thermal", gate="trace", motif="flat"), "T", "Cp")
    a.plot(t, c / MASS_N, c=TEAL, label="Trace")
    a.axhline(68.46413 / MASS_N, lw=0.95, color=GRAY, ls="--", label="Pure average")
    for s, clr, label, m in [
        ("Calvet", BLUE, "Calvet steps", "v"),
        ("ANL21", RUST, "ANL 2021", "o"),
        ("ANL20_S2", INK, "ANL 2020", "s"),
        ("ANL20_S3", INK, "", "s"),
    ]:
        d = rows("secondary_points", gate="trace", motif="flat", basis="nominal", set=s)
        u, v, y, w = col(d, "Ta", "Tb", "y", "scale")
        a.scatter((u + v) / 2, y, s=18, c=clr, marker=m, label=label)
        if s == "ANL21":
            a.errorbar(u, y, yerr=w, fmt="none", color=RUST, capsize=2, lw=1)
    a.set(
        xlim=(730, 1000),
        ylim=(1.46, 1.94),
        xlabel="Temperature  (K)",
        ylabel="Specific heat  (J/g/K)",
    )
    a.set_title("A   Nominal FLiNaK", loc="left")
    a.legend(ncol=2, loc="upper right", columnspacing=1, handlelength=1.4, fontsize=7.2)
    for k, c, name in [
        ("flat", TEAL, "Constant"),
        ("triangle", BLUE, "Triangle"),
        ("ring", RUST, "Five-site"),
        ("off", GRAY, "Absent"),
    ]:
        r = rows("cages_sim", gate="trace", motif=k, T=1200, sample="all")[0]
        x, y = float(r["max"]), float(r["H_rms"])
        b.scatter(x, y, color=c, s=53)
        b.text(
            x + (0.008 if k != "flat" else -0.008),
            y + 4,
            name,
            ha="left" if k != "flat" else "right",
            color=c,
            fontsize=8.5,
            weight="bold",
        )
    b.set(
        xlim=(0.14, 0.34),
        ylim=(185, 350),
        xlabel="Largest normalized secant error",
        ylabel="Energy contrast RMS  (J/mol)",
    )
    b.set_title("B   Simulated liquid at 1200 K", loc="left")
    finish(fig, "heat")


def reversal():
    fig, (a, b) = sub(h=2.85)
    x = np.linspace(0.0, 1.0, 301)
    for t, c in [(1140, BLUE), (1180, TEAL), (1200, GOLD), (1240, RUST)]:
        for k, ax in zip(("trace", "coherent"), (a, b)):
            h = surface(4, x, k)(float(t))[1]
            ax.plot(x, h, c=c, label=f"{t} K")
    for ax in (a, b):
        ax.axhline(0, color=GRAY, lw=0.9, ls="--")
        ax.set(xlabel="LiF mole fraction", xlim=(0, 1), ylim=(-1275, 1580))
        ax.legend(loc="upper left", ncol=2, columnspacing=1)
    a.set_ylabel("Mixing enthalpy  (J/mol)")
    a.set_title("A   Direct response in LiF–CsF", loc="left")
    b.set_title("B   Common energy shape", loc="left")
    finish(fig, "reversal")


def discriminant():
    fig, (a, b) = sub(h=2.88)
    t = rows("design_limits", gate="trace", contrast="three_T", curvature_loss=0)
    v = rows("design_limits", gate="trace", contrast="three_T", curvature_loss=100000)
    u = rows("design_scenarios", gate="trace", contrast="three_T")[0]
    x, y = col(t, "scale", "data_floor")
    a.fill_between(
        x, float(u["min"]), float(u["max"]), color=TEAL, alpha=0.16, label="Trace range"
    )
    a.plot(x, y, color=RUST, label="Data floor")
    a.plot(x, col(v, "data_floor")[0], color=GOLD, ls="--", label="Relaxed floor")
    a.axvline(1, ls=":", lw=0.9, color=GRAY)
    a.scatter([1], [y[1]], s=22, c=RUST)
    a.text(1.014, y[1] + 14, "387", color=RUST, fontsize=9)
    a.set(
        title=None,
        xlabel="Multiplier on reported widths",
        ylabel="Middle enthalpy above chord  (J/mol)",
        ylim=(0, 500),
        xlim=(0.9, 1.5),
    )
    a.set_title("A   One sample at three temperatures", loc="left")
    handles, labels = a.get_legend_handles_labels()
    a.legend(
        [handles[i] for i in [1, 2, 0]],
        [labels[i] for i in [1, 2, 0]],
        loc="upper right",
    )
    for drift, c in [(0.0, TEAL), (0.01, BLUE), (0.02, RUST)]:
        q = rows("design_drift", gate="trace", curvature_loss=0, drift=drift)
        x, y = col(q, "scale", "signed_gap")
        b.plot(x, y, color=c, label=f"L = {drift:.2f}")
    b.axhline(0, color=INK, lw=0.9, ls="--")
    b.axvline(1, ls=":", lw=0.9, color=GRAY)
    b.set_title("B   Separation after reference drift", loc="left")
    b.set(
        xlabel="Multiplier on reported widths",
        ylabel="Remaining gap  (J/mol)",
        ylim=(-280, 400),
        xlim=(0.9, 1.5),
    )
    b.legend(loc="upper right")
    finish(fig, "design")


if __name__ == "__main__":
    for fn in (
        overview,
        figure,
        envelopes,
        channels,
        shape,
        counts,
        transfer,
        contact,
        heat,
        reversal,
        discriminant,
    ):
        fn()
