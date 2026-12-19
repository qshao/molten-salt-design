"""Generate the two figures in the methods note."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sharing import HERE, observations, liquidus, binary, output
from capacity import VIB, LO, HI
from patches import patch

navy = "#153750"
teal = "#007d77"
rust = "#ba5028"
gray = "#526574"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.labelcolor": navy,
        "axes.titlecolor": navy,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.titleweight": "bold",
        "axes.titlesize": 10,
        "legend.frameon": False,
    }
)


def panels():
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 2.77), layout="constrained")
    for ax in axes:
        ax.grid(axis="y", color="#dfebed", lw=0.7)
        ax.set_axisbelow(True)
    return fig, *axes


def save(fig, name):
    fig.savefig(HERE / "results" / (name + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)


fig, ax, bx = panels()
x = np.linspace(0.015, 0.985, 441)
obs = observations()
points, _, z, _ = obs["liquidus"]
rows = []
for case, label, color, style in [
    ("bulk", "Bulk stiffness", rust, "--"),
    ("contact", "Contact stiffness", teal, "-"),
]:
    temp = liquidus(x, case)
    heat = binary(x, 1176.0, case)[1] / 1000
    rows.extend((case, a, b, c) for a, b, c in zip(x, temp, heat))
    ax.plot(x, temp, style, color=color, lw=2, label=label)
    bx.plot(x, heat, style, color=color, lw=2)
output("curves", "case xLi liquidus_K H1176_kJ_mol", rows)
ax.scatter(points, z, color=navy, s=17, zorder=4, edgecolor="white", linewidth=0.5)
ax.set(xlabel="LiF mole fraction", ylabel="Liquidus (K)", xlim=(0, 1), ylim=(730, 1145))
ax.legend(loc="upper center", fontsize=8)
ax.set_title("A   LiF–KF phase boundary", loc="left")
points, _, z, b = obs["H1176"]
bx.errorbar(points, z / 1000, yerr=b / 1000, fmt="o", color=navy, capsize=2, ms=4, zorder=4)
bx.set(xlabel="LiF mole fraction", ylabel="Mixing enthalpy (kJ/mol)", xlim=(0, 1))
bx.set_title("B   Calorimetry at 1176 K", loc="left")
save(fig, "phases")

fig, ax, bx = panels()
vib = (VIB.values(HI)[1] - VIB.values(LO)[1]) / (HI - LO)
pooled = 7.6575 - vib
for a in ax, bx:
    a.axhspan(pooled - 1.0775, pooled + 1.0775, color="#ccebe6", alpha=0.8)
    a.axhline(pooled, color=teal, lw=1)
    a.set_ylim(0.5, 10.3)
    a.set_xlabel("Two-state units per independent group")
data = np.genfromtxt(HERE / "results/capacity.csv", delimiter=",", names=True)
ax.plot(data["n"][:10], data["secant"][:10], "-o", ms=4, lw=1.6, color=navy)
ax.set(
    xticks=[1, 2, 3, 4, 5, 6, 7, 8, 9, 10], ylabel=r"Ordering contribution (J mol$^{-1}$ K$^{-1}$)"
)
ax.set_title("A   Maximum for any fixed spectrum", loc="left")
ax.text(1.1, 9.3, "Pooled estimate ± reported scale", color=teal, fontsize=8)
ns = 2 ** np.arange(1, 11)
y = [(patch(int(n), HI)[1] - patch(int(n), LO)[1]) / (HI - LO) - vib for n in ns]
bx.set_xscale("log", base=2)
bx.plot(ns, y, "-o", color=rust, ms=4, lw=1.6)
bx.set_xticks(ns[::2], labels=ns[::2])
bx.set_title("B   Fixed cooperative Hamiltonian", loc="left")
bx.text(2.1, 9.3, "Equimolar LiF–KF, 884–1083 K", color=teal, fontsize=8)
save(fig, "capacity")
