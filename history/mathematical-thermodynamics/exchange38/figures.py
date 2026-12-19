"""Create the comparison and the two independent checks."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from core import read, OUT, HERE, DATA, PRIOR

navy, teal, gold, gray = "#192f49", "#00796d", "#bc4b26", "#8092a7"
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#b8c6d0",
        "text.color": navy,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
    }
)


def page(title, desc):
    fig = plt.figure(figsize=(11, 7))
    fig.text(0.06, 0.94, "MOLTEN SALTS     /     STUDY 38", color=teal, weight="bold")
    fig.text(0.06, 0.87, title, fontsize=20, weight="bold")
    fig.text(0.06, 0.82, desc, fontsize=11)
    return fig


def panel(f, box, title, grid="x"):
    ax = f.add_axes(box)
    ax.set_title(title, loc="left", pad=10, fontsize=12, weight="bold")
    ax.grid(axis=grid, color="#e5ebf0")
    ax.set_axisbelow(True)
    return ax


def vals(rows, k):
    return np.array([float(r[k]) for r in rows])


def compare():
    f = page(
        "Distinct terms reduce the largest errors",
        "Each line connects Study 37 (gray circle) to the proposed model (green diamond). The shaded band marks 0–10 K.",
    )
    data = read(OUT / "systems.csv")
    old = [r for r in data if r["name"] == "Study37" and len(r["s"]) >= 3]
    new = [r for r in data if r["name"] == "bridge" and len(r["s"]) >= 3]
    order = np.argsort(vals(new, "peak"))[::-1]
    ions = dict(L="Li", N="Na", K="K", R="Rb", C="Cs")
    labels = [
        "–".join(ions[c] for c in r["s"]) + "  /  " + r["a"] + "   (" + r["n"] + ")"
        for r in new
    ]
    for j, k in enumerate(["rms", "peak"]):
        ax = panel(
            f,
            [0.245 + 0.375 * j, 0.20, 0.328, 0.52],
            ["RMS error  (K)", "Largest absolute error  (K)"][j],
        )
        ax.axvspan(0, 10, color="#e2f4ed")
        y = np.arange(len(order))
        a, b = vals(old, k)[order], vals(new, k)[order]
        ax.hlines(y, a, b, color="#9eb4bf", lw=2)
        ax.scatter(a, y, color=gray, s=38, label="Study 37")
        ax.scatter(b, y, color=teal, marker="D", s=29, label="Study 38")
        ax.set(
            yticks=y,
            yticklabels=[] if j else np.array(labels)[order],
            ylim=(13.6, -0.6),
            xlim=(0, 81),
            xticks=range(0, 81, 10),
        )
        ax.tick_params(axis="y", length=0, pad=10)
    f.text(
        0.06,
        0.106,
        "Numbers in parentheses count observations. Only three observations cover the two four-cation systems.",
        weight="bold",
    )
    f.text(
        0.06,
        0.064,
        "These 89 records have RMS error 20.33 K and peak error 60.31 K. The other 302 records retain the parent predictions.",
    )
    f.savefig(HERE / "compare.png", dpi=145)
    return f


def checks():
    f = page(
        "Where the proposed model still fails",
        "A missed slope in a ternary liquidus and a cross-property test for CsF in FLiNaK reveal different limitations.",
    )
    ax = panel(f, [0.09, 0.28, 0.38, 0.43], "NaF–KF–CsF     /     Dixon Fig. 10a", "y")
    curves = read(OUT / "curves.csv")
    for name, label, color in [
        ("Study37", "Study 37", gray),
        ("bridge", "Study 38", teal),
        ("bridge4", "Two blocked states", gold),
    ]:
        w = [r for r in curves if r["name"] == name and r["panel"] == "10a"]
        ax.plot(vals(w, "x"), vals(w, "T"), label=label, c=color, lw=2)
    w = [
        r
        for r in read(PRIOR / "results/points.csv")
        if r["law"] == "JV12" and r["panel"] == "10a"
    ]
    ax.errorbar(
        vals(w, "x"),
        vals(w, "T"),
        xerr=vals(w, "xhi") - vals(w, "x"),
        yerr=vals(w, "hi") - vals(w, "T"),
        fmt="o",
        c=navy,
        capsize=3,
    )
    ax.set(xlabel="NaF  (mol%)", ylabel="Upper temperature  (K)", ylim=(835, 960))
    ax.legend(frameon=False, loc="upper left", fontsize=9)
    ax = panel(
        f, [0.568, 0.28, 0.38, 0.43], "FLiNaK + CsF     /     two protocols", "y"
    )
    path = read(OUT / "path.csv")
    for name, rule, color, label in [
        ("bridge", "none", teal, "Study 38"),
        ("bridge4", "full", gold, "Four-cation alternative"),
    ]:
        w = [r for r in path if r["name"] == name and r["rule"] == rule]
        ax.plot(100 * vals(w, "x"), vals(w, "T"), c=color, label=label, lw=2)
    ax.plot([0, 100 * DATA[768].x[-1]], [DATA[12].t, DATA[768].t], "o", c=navy)
    ax.errorbar([10], [DATA[19].t], yerr=[3], fmt="o", c=navy, capsize=3)
    ax.set(
        xlabel="Added CsF  (mol%)",
        ylabel="Upper temperature  (K)",
        ylim=(722, 736),
        xlim=(-0.4, 10.5),
    )
    ax.legend(frameon=False, loc="lower left", fontsize=9)
    f.text(
        0.06,
        0.145,
        "Left   •   Bars show plot-reading ranges. The largest error remains 48.17 K even after allowing for these ranges.",
    )
    f.text(
        0.06,
        0.102,
        "Right   •   Points show the host, INL endset and Dixon heating. The apparent increase between studies needs a matched test.",
    )
    f.text(
        0.06,
        0.059,
        "The alternative improves vapor pressure at 900 K but doubles the error for the four-cation chloride from 21.09 to 45.54 K.",
    )
    return f


with PdfPages(HERE / "study38.pdf", metadata={"CreationDate": None}) as pdf:
    for draw in (compare, checks):
        fig = draw()
        pdf.savefig(fig)
        plt.close(fig)
