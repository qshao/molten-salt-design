"""Graphical abstract for the manuscript. Render the construction used in Fig. 1D."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

root = Path(__file__).resolve().parent
with (root / "results/profiles24.csv").open() as data:
    profile = [row for row in csv.DictReader(data) if row["system"] == "NC-F"]
x = [float(row["x"]) for row in profile]
entropy = [-8.314462618 * float(row["q"]) for row in profile]
navy, teal, rust = "#142F49", "#007571", "#AA4024"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "pdf.fonttype": 42})
fig = plt.figure(figsize=(50 / 25.4, 60 / 25.4))
fig.text(.5, .93, "NaF–CsF liquidus", ha="center", color=navy, weight="bold", size=10)
fig.text(.5, .859, "22 readings within ±24 K", ha="center", color=navy)
fig.text(.5, .794, "Fixed eutectic and mixing enthalpy", ha="center", color=navy, size=6.6)
ax = fig.add_axes([.268, .294, .69, .445])
ax.plot(x, entropy, color=teal, lw=1.55)
ax.axhline(0, color="#8395A3", lw=.6, zorder=0)
with (root / "results/limits24.csv").open() as data:
    for p in csv.DictReader(data):
        if p["system"] == "NC-F" and p["id"] in ("57", "55", "68"):
            ax.plot(float(p["x"]), float(p["entropy"]), "o", ms=4, markeredgewidth=.45,
                    mec="white", color=rust)
ax.set(xlim=(.215, 1.02), ylim=(-.156, .156))
ax.xaxis.set_major_locator(FixedLocator([.3, .5, .7, .9]))
ax.yaxis.set_major_locator(FixedLocator([-.1, 0, .1]))
ax.set_xlabel("NaF mole fraction", color=navy, labelpad=2)
ax.set_ylabel(r"$\overline{S}^{\,\mathrm{E}}_{\mathrm{NaF}}$  [J/(mol K)]", color=navy, labelpad=1)
ax.tick_params(length=2, colors=navy, pad=2)
ax.spines[["top", "right"]].set_visible(False)
ax.spines[["bottom", "left"]].set_color(navy)
fig.text(.5, .08, "Two entropy minima", ha="center", color=teal, weight="bold", size=8)
fig.text(.5, .023, "with two readings at 40 mol% NaF", ha="center", color=navy, size=6.4)
fig.savefig(root / "graphical.pdf", metadata={"CreationDate": None, "Author": "Qing Shao"})
