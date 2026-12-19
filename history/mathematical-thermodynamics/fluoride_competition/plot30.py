"""Two vector figures with fixed axis ranges and named evidence."""

import csv
import matplotlib.pyplot as plt
import numpy as np


def rows(name):
    with open("results/" + name + ".csv") as f:
        return list(csv.DictReader(f))


ink = "#16374d"
sea = "#007568"
orange = "#ad4617"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a7bec7",
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "pdf.fonttype": 42,
    }
)


def finish(fig, key):
    fig.savefig(
        "results/" + key + ".pdf",
        bbox_inches="tight",
        pad_inches=0.05,
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)


def points():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.1, 2.65), layout="constrained")
    r = rows("gates")
    names = [
        "none",
        "shared_6_balance",
        "charge_6_balance",
        "shared+charge+vib_6_balance",
        "wall_6_balance",
    ]
    labels = ["Reference", "Shared", "Charge", "Combined", "Wall"]
    data = {
        u["law"]: u for u in r if u["projection"] == "kohler" and u["bg"] == "trace"
    }
    y = np.arange(len(names))[::-1]
    for a, k, c, shift, tag in [
        (ax, "QX", ink, 0.16, "Ternary X"),
        (ax, "QY", sea, -0.16, "6% NaF trial"),
    ]:
        v = [float(data[i][k]) for i in names]
        a.barh(y + shift, v, height=0.29, color=c, label=tag)
        a.axvline(
            -float(data["none"]["DX" if k == "QX" else "DY"]), color=c, lw=1.3, ls=":"
        )
    ax.set(
        yticks=y,
        yticklabels=labels,
        xlim=(-10, 870),
        xticks=[0, 200, 400, 600, 800],
        xlabel="Free energy change (J/mol)",
    )
    ax.legend(loc="upper right", frameon=False, fontsize=8, bbox_to_anchor=(0.96, 1.03))
    ax.set_title(
        "A   Required increases are dotted", fontsize=10, loc="left", weight="bold"
    )
    bx.set_title("B   Pressure at 900 K", fontsize=10, loc="left", weight="bold")
    bx.axvspan(0.502, 0.538, color="#98d8c5", alpha=0.75)
    for i, j in zip(names, y):
        v = float(data[i]["pressure"])
        bx.plot(v, j, "o", ms=6, color=sea if abs(v - 0.52) < 0.018 else orange)
        bx.text(v + 0.025, j, f"{v:.3f}", va="center", fontsize=8)
    bx.set(
        yticks=y,
        yticklabels=[],
        xlim=(0.45, 1.19),
        ylim=ax.get_ylim(),
        xlabel="Cs-bearing pressure (Pa)",
    )
    bx.grid(axis="y", color="#daeaed", lw=0.6)
    finish(fig, "response")


def evidence():
    fig, ax = plt.subplots(figsize=(7.1, 2.42), layout="constrained")
    r = rows("tangent")
    high = [661.2, 666.2, 671.2, 681.2]
    ax.axhspan(-105, 0, color="#e3f4ef")
    ax.axhline(0, lw=0.8, color=ink)
    for key, gas, label, color, s in [
        ("balanced", 0, "Conserving, phase only", ink, "o"),
        ("balanced", 1, "Conserving, with pressure", sea, "s"),
        ("union", 1, "Full set, with pressure", orange, "^"),
    ]:
        a = [
            float(u["upper"])
            for u in r
            if u["group"] == key
            and u["test"] == "both"
            and int(u["gas"]) == gas
            and u["T"] == "659.15"
        ]
        ax.plot(high, a, marker=s, lw=1.25, label=label, color=color, ms=5)
    ax.set(
        xlabel="Temperature by which X is assumed fully liquid (K)",
        ylabel="Upper bound (J/mol)",
        xticks=high,
        ylim=(-105, 250),
    )
    ax.legend(frameon=False, loc="upper left", fontsize=8)
    ax.text(680, -68, "Excluded", color=sea, ha="right", weight="bold")
    finish(fig, "witness")


if __name__ == "__main__":
    points()
    evidence()
