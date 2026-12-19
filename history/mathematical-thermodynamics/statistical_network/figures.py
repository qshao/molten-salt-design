"""Vector illustrations from the saved numerical tables."""

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from base29 import read, OUT
from nodes29 import NETS, cell

ink = "#17354C"
teal = "#007965"
rust = "#BD522E"
blue = "#356EB1"
gold = "#926611"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.labelcolor": ink,
        "axes.titlecolor": ink,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.edgecolor": "#B4C3CD",
        "axes.grid": True,
        "grid.color": "#E2E9EC",
        "axes.axisbelow": True,
        "axes.grid.axis": "y",
        "pdf.fonttype": 42,
    }
)


def finish(f, k):
    f.tight_layout(pad=0.95, w_pad=1.7)
    f.savefig(OUT / (k + ".pdf"), metadata={"CreationDate": None, "ModDate": None})
    plt.close(f)


def nodes():
    fig, ax = plt.subplots(1, 2, figsize=(8.25, 2.65))
    z = np.linspace(0, 0.8, 301)
    *_, E, F = next(NETS["conserve_strain"].crust("LKC").model.cells())
    for label, m, col in [
        ("Frozen", "fixed", ink),
        ("Free", "free", rust),
        ("Conserved", "conserve", teal),
    ]:
        b, _, _, p, u = cell(z, 700.0, E, F, m)
        for q, y in zip(ax, [p, b[2]]):
            q.plot(z, y, lw=2, color=col, label=label)
    for a, title in zip(
        ax, ["Isolated-state probability", "Node heat capacity (J mol⁻¹ K⁻¹)"]
    ):
        a.set_title(title)
        a.set_xlabel("CsF mole fraction")
    ax[0].legend(frameon=False)
    finish(fig, "node")


def trade():
    f, ax = plt.subplots(1, 2, figsize=(8.25, 3.05))
    a, b = ax
    a.axvspan(0.502, 0.538, color="#D6EDE9")
    a.axhspan(659.15, 663.95, color="#D6EDE9")
    labs = {
        "SP": ("SP", ink, -23, 4),
        "RK": ("RK", ink, 3, 3),
        "MQ": ("MQ", ink, -20, -12),
        "fixed": ("Frozen", teal, 6, 1),
        "free": ("Free", blue, -2, 6),
        "conserve": ("Conserved", blue, 6, -7),
        "conserve_strain": ("Conserved + strain", rust, 6, -5),
        "free_strain": ("Free + strain", rust, -26, 10),
        "fixed_strain": ("Frozen + strain", rust, -34, 5),
    }
    for r in read("score"):
        lab, col, u, v = labs[r["name"]]
        p, t = float(r["pressure"]), float(r["onset"])
        a.scatter(p, t, color=col, s=32)
        a.annotate(
            lab, (p, t), (u, v), textcoords="offset points", color=col, fontsize=8
        )
    a.set(
        xlim=(0.39, 0.98),
        ylim=(597, 674),
        xlabel="Cs-equivalent pressure at 900 K (Pa)",
        ylabel="First liquid (K)",
    )
    a.set_title("Two targets for one liquid")
    a.scatter(0.52, 661.55, color=ink, marker="+", s=60)
    for lab, col in [("fixed", teal), ("conserve", blue), ("conserve_strain", rust)]:
        rows = [r for r in read("melt") if r["name"] == lab and r["batch"] == "S6_10"]
        t = np.array([float(r["T"]) for r in rows])
        mass = [100 * float(r["mass"]) for r in rows]
        b.plot(
            np.r_[600, t[0], t], [0, 0, *mass], lw=1.8, color=col, label=labs[lab][0]
        )
    b.axvline(663.3, color=ink, ls="--", lw=1)
    b.annotate("DSC 663.3 K", (665, 21), fontsize=8)
    b.set(
        xlabel="Temperature (K)",
        ylabel="Mass melted (%)",
        xlim=(600, 741),
        ylim=(-3, 105),
    )
    b.set_title("10 mol% CsF in FLiNaK")
    b.legend(frameon=False, loc="upper left", fontsize=8)
    finish(f, "trade")


def bound():
    f, ax = plt.subplots(1, 2, figsize=(8.25, 2.85))
    for label, col, k in [
        ("49 laws", teal, "network"),
        ("68 laws", blue, "trees"),
        ("71 laws", rust, "all"),
    ]:
        v = [
            [float(r["T"]), float(r["upper"])]
            for r in read("separation")
            if r["panel"] == k
        ]
        x, y = np.array(v).T
        ax[0].plot(x, y, "o-", color=col, label=label, ms=4)
    ax[0].axhline(0, color=ink, lw=1)
    ax[0].set(xlabel="Assumed lower bound on onset (K)", ylabel="Upper bound (J/mol)")
    ax[0].set_title("Pressure and first liquid")
    ax[0].legend(frameon=False, fontsize=8)
    for h, col in [(25000, teal), (40000, rust)]:
        rows = [r for r in read("face") if float(r["Hmax"]) == h]
        for j, x in enumerate([0, 0.01, 0.02, 0.03]):
            vals = [float(r["upper"]) for r in rows if float(r["scale"]) == x]
            ax[1].scatter(
                np.full(len(vals), j + (0.07 if h > 30000 else -0.07)),
                vals,
                color=col,
                s=20,
                alpha=0.85,
                label=f"{h / 1000:g} kJ/mol" if j == 0 else None,
            )
    ax[1].axhline(0, color=ink, lw=1)
    ax[1].set_xticks(range(4))
    ax[1].set(
        xlabel="Ternary composition shift (mol% points)", ylabel="Upper bound (J/mol)"
    )
    ax[1].set_title("Insertion test at 659.15 K")
    ax[1].legend(frameon=False, fontsize=8)
    finish(f, "bound")


if __name__ == "__main__":
    nodes()
    trade()
    bound()
