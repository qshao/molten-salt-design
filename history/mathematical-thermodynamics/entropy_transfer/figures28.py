"""Report graphics. All symbols come from the local tables or analytical model."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from base28 import OUT, read
from pathscores import TERM, MAIN
from junctions28 import candidate
from binary import liquidus
from quantum28 import CANDIDATES
from plane28 import X, N, cost, stress, T3
from electronic import correction
from vapor28 import feed
from vapor_limit import path
from window28 import along

ink = "#16374d"
sea = "#007568"
gold = "#cc6422"
grey = "#546e80"
sky = "#3a79ad"
pink = "#923e68"
lite = "#e6f3f0"
P = {
    "size": "common",
    "scope": "bath",
    "response": TERM,
    "ref": "SP",
    "middle": "carry",
}
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.titlesize": 10.2,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "axes.titlepad": 8,
        "axes.titlecolor": ink,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": grey,
        "ytick.color": grey,
        "axes.edgecolor": "#9eb2bc",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.axisbelow": True,
        "axes.grid": True,
        "grid.color": "#dce6eb",
        "grid.linewidth": 0.52,
        "lines.linewidth": 1.8,
        "legend.fontsize": 8.2,
        "legend.frameon": False,
        "legend.handlelength": 1.6,
        "pdf.fonttype": 42,
        "axes.labelsize": 9,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
    }
)


def rows(src, **q):
    return [r for r in read(src) if all(r[k] == v for k, v in q.items())]


def col(r, key):
    return np.array([float(i[key]) for i in r])


def frame(n=2, h=2.72, w=7.0):
    return plt.subplots(1, n, figsize=(w, h), layout="constrained")


def save(fig, k):
    fig.savefig(OUT / (k + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def host():
    f, (a, b) = frame(h=2.9)
    for i, (g, code, c) in enumerate(
        [
            ("fixed", "Fixed field", grey),
            ("dipole", "Dipole", sky),
            ("trace", "Trace", sea),
        ]
    ):
        r = rows("path_grid", gate=g, **P)
        z = col(r, "peak")
        a.step(
            np.sort(z),
            100 * np.arange(1, len(z) + 1) / len(z),
            color=c,
            label=code,
            where="post",
        )
        v = col(r, "second")
        b.scatter(z, v, color=c, label=code, s=6, alpha=0.62, edgecolors="none")
    a.set(
        xlabel="Worst absolute error / width",
        ylabel="Scenarios at or below (%)",
        title="A   Worst of 30 readings",
    )
    a.set_ylim(0, 104)
    a.axvline(2, ls=":", lw=1.2, c=gold)
    a.legend(loc="lower right")
    b.fill_between([1, 2], 0, 1.5, color=lite, zorder=-1)
    b.set(
        xlim=(1.22, 3.18),
        ylim=(0.65, 2.95),
        xlabel="Worst absolute error / width",
        ylabel="Second largest / width",
        title="B   Repeated large errors",
    )
    b.axhline(1.5, c=gold, lw=1.1, ls=":")
    b.axvline(2, c=gold, lw=1.1, ls=":")
    save(f, "risk")


def phases():
    f, axes = frame(h=3.15)
    for j, a in zip([3, 4], axes):
        x = np.linspace(0.115, 0.865, 420)
        if j == 3:
            for law, rule, c, name in [
                ("legacy", "equal", grey, "Earlier"),
                ("vector", "noise", sea, "Vector"),
            ]:
                e = candidate(3, law, rule, "retain")
                a.plot(x, liquidus(e, x)[0], color=c, label=name)
            r = rows(
                "main_barton",
                law="vector",
                rule="noise",
                mode="screen_axial",
                ref="SP",
                middle="carry",
            )
            a.scatter(
                col(r, "xLi"),
                col(r, "y"),
                color=gold,
                edgecolors="white",
                s=24,
                zorder=3,
                label="Barton",
            )
            a.set(ylabel="Last-solid temperature (K)", title="A   LiF + RbF")
        else:
            a.plot(
                x,
                liquidus(MAIN.crust("LC").edge, x)[0],
                color=sea,
                label="Trace family",
            )
            for key, lab, c, m in [
                ("thesis", "Thesis", pink, "o"),
                ("S3", "Table S3", gold, "D"),
                ("L4", "Fig. 4", sky, "+"),
            ]:
                r = rows("final_binary", model="trace", sys="LC", group=key)
                a.scatter(
                    col(r, "a"),
                    col(r, "T"),
                    s=26,
                    facecolors=c if m != "o" else "none",
                    edgecolors=c if m != "+" else None,
                    marker=m,
                    label=lab,
                    zorder=4,
                )
            a.set(title="B   LiF + CsF")
        a.set(xlabel="Mole fraction LiF", xlim=(0.10, 0.89), ylim=(705, 1155))
        a.legend(loc="upper center", ncol=2, columnspacing=0.9, handletextpad=0.4)
    save(f, "edges")


def cuts():
    f, a = frame(1, 2.88)
    where = 0
    keys = ["6a", "6b", "8a", "8b", "10a", "10b", "10c", "10d"]
    ticks = []
    a.axhspan(-20, 20, color=lite)
    a.axhline(0, lw=1, c=grey)
    for i, k in enumerate(keys):
        r = rows(
            "final_panels",
            model="trace",
            panel=k,
            type="upper",
            cut="S5" if i < 2 else "printed",
        )
        r.sort(key=lambda z: float(z["axis"]))
        x = where + np.arange(len(r))
        ticks.append(x.mean())
        a.scatter(
            x,
            col(r, "err"),
            s=20,
            color=sea if i < 2 else sky if i < 4 else pink,
            edgecolors="white",
            lw=0.4,
            zorder=3,
        )
        if i < 2:
            u = rows(
                "final_panels", model="trace", panel=k, type="upper", cut="printed"
            )
            u.sort(key=lambda z: float(z["axis"]))
            a.scatter(x, col(u, "err"), s=16, facecolor="none", edgecolor=gold)
        where += len(r) + 1
        if i < 7:
            a.axvline(where - 1, color="#b7c9d1", lw=0.7)
    a.set(
        xticks=ticks,
        xticklabels=keys,
        ylabel="Predicted minus reported (K)",
        xlabel="Dixon panel, increasing plotted coordinate within each",
        xlim=(-1, where - 1),
        ylim=(-79, 150),
    )
    a.grid(axis="x", visible=False)
    a.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                ls="",
                color=c,
                mfc=c if j != 3 else "none",
                ms=5,
                label=t,
            )
            for j, (c, t) in enumerate(
                [
                    (sea, "Li–Na–Cs, S5 ratios"),
                    (sky, "Li–K–Cs"),
                    (pink, "Na–K–Cs"),
                    (gold, "Li–Na–Cs, printed"),
                ]
            )
        ],
        loc="upper right",
        ncol=2,
        columnspacing=0.7,
        handletextpad=0.3,
    )
    save(f, "panels")


def pressure():
    f, (a, b) = frame(h=2.99)
    for r, c, tag in [
        (TERM, sea, "Six sites"),
        ("large:optical:12x2", sky, "Twelve, two axes"),
        ("born", gold, "Contrast"),
        ("off", grey, "No extra field"),
    ]:
        s = [
            z
            for z in rows("direction_curve", response=r)
            if float(z["fraction"]) <= 0.13
        ]
        x = 100 * col(s, "fraction")
        a.plot(x, col(s, "p"), color=c, label=tag)
        b.plot(x, col(s, "gap659") / 1000, color=c)
    a.errorbar(4.3, 0.52, 0.018, fmt="o", ms=4.5, c=pink, zorder=5, capsize=3)
    a.set(
        xlim=(0, 12),
        ylim=(0, 5.5),
        xlabel="CsF (mol %)",
        ylabel="Cs equivalent (Pa)",
        title="A   Vapor at 900 K",
    )
    a.legend(loc="upper left")
    b.set(
        xlim=(0, 12),
        xlabel="CsF (mol %)",
        ylabel="Gap to four solids (kJ/mol)",
        title="B   Liquid trial at 659.15 K",
    )
    b.axhline(0, c=ink, ls=":", lw=1)
    b.set_ylim(-0.95, 2.05)
    save(f, "vapor")


def melt():
    f, axes = frame(h=3.02)
    for i, (a, name, lo, hi, label) in enumerate(
        zip(
            axes,
            ["INL", "S6"],
            [651.75, 663.3],
            [726.05, 729.5],
            ["A   10 wt % CsF", "B   10 mol % CsF"],
        )
    ):
        r = rows("melt_curve", model="trace", batch=name)
        t = col(r, "T")
        a.plot(np.r_[610, t[0], t], np.r_[0, 0, col(r, "mass") * 100], color=sea)
        a.set(xlim=(610, 752), ylim=(-3, 106), xlabel="Temperature (K)", title=label)
        for v, tag, c in [(lo, "First", gold), (hi, "Last", sky)]:
            a.axvline(v, color=c, ls="--", lw=1.1)
            y = 100 * np.interp(v, t, col(r, "mass"))
            a.scatter([v], [y], color=c, s=24, zorder=4)
        a.text(lo - 4, 89 if i == 0 else 40, "Onset", c=gold, ha="right")
        a.text(hi - 3, 6, "Endset" if i == 0 else "Liquidus", c=sky, ha="right")
        a.text(
            lo + 5,
            32 if i == 0 else 63,
            ("22.3%" if i == 0 else "71.5%"),
            c=ink,
            weight="bold",
        )
    axes[0].set_ylabel("Liquid by mass (%)")
    save(f, "melt")


def window():
    f, (a, b) = frame(h=2.96)
    c = MAIN.crust("LNKC")
    z = np.arange(1, 181) / 1000
    t = 659.15
    a.plot(
        z * 100, stress(c, t, T3, 25000, z)[-1] / 1000, c=gold, label="Minimum required"
    )
    for k, tag, h in [
        ("trace", "Trace", sea),
        ("liquid_soft_coupled+zero", "Shell", sky),
    ]:
        a.plot(
            z * 100, cost(CANDIDATES[k].crust("LNKC"), t, z)[2] / 1000, c=h, label=tag
        )
    a.set(
        title="A   NaF added to the ternary",
        xlabel="NaF (mol %)",
        ylabel="Insertion excess (kJ/mol NaF)",
        ylim=(-2, 10),
        xlim=(0, 18),
    )
    a.legend(loc="upper right")
    from vapor_limit import FRACTIONS

    u = FRACTIONS
    b.plot(u * 100, path(c, t)[0], color=sea, label="CsF into FLiNaK")
    b.plot(u * 100, along(c.model, t, u), color=sky, label="NaF into ternary")
    for h in [0.67649, 2.447]:
        b.axhline(h, ls="--", lw=1, c=gold)
    b.set(
        title="B   Opposing shape demands",
        xlabel="Added salt (mol %)",
        ylabel="Curvature / ideal curvature",
        xlim=(0, 100),
        ylim=(0.22, 2.69),
    )
    b.legend(loc="upper right", bbox_to_anchor=(1, 0.89))
    save(f, "paths")


def quantum():
    f, (a, b) = frame(h=3.0)
    z = np.linspace(0.001, 0.4, 225)
    for u, name, c in [
        ("F", "Fluoride only", grey),
        ("coupled", "Coupled", sea),
        ("zero", "Zero point", gold),
    ]:
        e = correction("LNKC", "liquid_soft_" + u, feed(z), False)[0]
        a.plot(100 * z, e, c=c, label=name)
        y = X + z[:, None] * (N - X)
        b.plot(100 * z, correction("LNKC", "liquid_soft_" + u, y, False)[0], c=c)
    a.set(
        title="A   CsF into FLiNaK",
        xlabel="CsF (mol %)",
        ylabel="Beyond binary terms (J/mol)",
    )
    b.set(title="B   NaF into LiF–KF–CsF", xlabel="NaF (mol %)")
    a.legend(loc="upper right", bbox_to_anchor=(1, 0.86))
    save(f, "energy")


def separation():
    f, (a, b) = frame(h=3.24)
    r = rows("witness_expanded", T="659.15")
    a.fill_between([-22, -6.6766], 0, 3, color=lite)
    a.axvline(-6.6766, c=grey, ls=":", lw=1.1)
    a.axhline(0, c=grey, lw=1)
    x = np.linspace(-22, 20, 151)
    a.plot(x, 0.08 * (x + 6.6766) - 0.21526, c=ink, ls="--", lw=1)
    for keys, tag, c in [
        (r[32:], "Other field laws", sky),
        (r[2:32], "Shell models", gold),
        (r[:2], "Reference and off", sea),
    ]:
        a.scatter(
            col(keys, "mu") / 1000,
            col(keys, "d") / 1000,
            color=c,
            s=20,
            edgecolor="white",
            lw=0.4,
            zorder=4,
            label=tag,
        )
    a.set(
        xlim=(-22, 20),
        ylim=(-2.3, 2.3),
        xlabel="CsF excess potential at 900 K (kJ/mol)",
        ylabel="Liquid gap at 659.15 K (kJ/mol)",
        title="A   The same weights at both states",
    )
    a.text(-20, 1.56, "Allowed by\nupper limits", c=sea, weight="bold")
    a.legend(loc="lower right", handletextpad=0.2)
    for suf, tag, c in [("", "32 models", sea), ("_expanded", "44 models", sky)]:
        s = rows("inequality" + suf, gas="piecewise", n="2")
        b.plot(col(s, "T"), col(s, "P_necessary"), color=c, marker=".", ms=5, label=tag)
    b.axhspan(0.502, 0.538, color="#fac9aa")
    b.axhline(0.52, color=gold, lw=1.2)
    b.set(
        xlim=(620, 663),
        ylim=(0, 1.68),
        title="B   Necessary pressure bound",
        xlabel="Proposed first melting (K)",
        ylabel="Lower bound at 900 K (Pa)",
    )
    b.legend(loc="upper left")
    save(f, "separator")


def properties():
    f, (a, b) = frame(h=2.87)
    x = np.linspace(0.005, 0.995, 230)
    m = MAIN.crust("LK").model
    z = m.build(np.stack((x, 1 - x), -1))
    for t, c in zip((1121, 1176, 1360), (sky, sea, gold)):
        r = rows("path_host", gate="trace", group="H" + str(t), **P)
        a.plot(x, z.bulk(float(t))[1] / 1000, c=c, label=f"{t} K")
        a.errorbar(
            col(r, "xLi"),
            col(r, "y") / 1000,
            col(r, "width") / 1000,
            fmt=".",
            ms=5,
            color=c,
            linewidth=0.8,
            capsize=1.5,
        )
    a.set(
        title="A   LiF–KF mixing enthalpy",
        xlim=(0, 1),
        xlabel="Mole fraction LiF",
        ylabel="Mixing enthalpy (kJ/mol)",
    )
    a.legend(
        ncol=3, loc="lower center", columnspacing=0.55, handletextpad=0.2, fontsize=7.5
    )
    a.set_ylim(-7.4, 0.3)
    r = rows("external_heat", scope="bath", gate="trace", basis="nominal")[:7]
    y = np.arange(len(r))[::-1]
    b.plot([col(r, "observed"), col(r, "predicted")], [y, y], color="#acc4cd", lw=2)
    b.scatter(col(r, "predicted"), y, c=sea, label="Model", s=18, zorder=4)
    b.scatter(col(r, "observed"), y, c=gold, label="Reported", s=18, zorder=4)
    b.set(
        yticks=y,
        yticklabels=[
            "ANL 20, S2",
            "ANL 20, S3",
            "ANL 21",
            "Rud 20",
            "Rud 10",
            "Rud 5",
            "Calvet",
        ],
        xlabel="Mean heat capacity (J/g/K)",
        ylim=(-1.65, 6.65),
        title="B   Nominal FLiNaK",
    )
    b.legend(
        ncol=2, loc="lower center", columnspacing=0.7, handletextpad=0.1, fontsize=7.5
    )
    save(f, "properties")


if __name__ == "__main__":
    host()
    properties()
    phases()
    cuts()
    pressure()
    melt()
    window()
    quantum()
    separation()
