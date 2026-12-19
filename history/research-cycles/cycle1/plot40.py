"""Plot the nominal solid-composition constraints for the 948 K upper marker."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy.spatial import ConvexHull
from context40 import DATA, OUT, read, np


def xy(x):
    return np.asarray(x) @ np.array([[0.5, 3**0.5 / 2], [0.0, 0.0], [1.0, 0.0]])


def run():
    fig, axs = plt.subplots(
        1, 2, figsize=(11.5, 5.1), gridspec_kw={"width_ratios": [1, 1.05]}
    )
    fig.subplots_adjust(top=0.8, bottom=0.2, wspace=0.24, left=0.08, right=0.965)
    navy = "#102e46"
    red = "#b23423"
    teal = "#08766d"
    gold = "#c17c1d"
    fig.text(
        0.045,
        0.925,
        "Which solid could produce the high NaF–KF–CsF arrest?",
        color=navy,
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.045,
        0.866,
        "Nominal readings from two composition cuts  •  Common test temperature of 929.86 K",
        fontsize=11,
        color="#425467",
    )
    ax = axs[0]
    for name, ids, col, m, off in [
        ("10a   KF/CsF = 0.382", [749, 750, 751], navy, "o", -15),
        ("10b   KF/CsF = 0.6525", [752, 753, 754], teal, "s", 9),
    ]:
        x = np.array([DATA[i].x[0] for i in ids])
        y = np.array([DATA[i].t for i in ids])
        ax.errorbar(x, y, 10, fmt=m, color=col, capsize=3, ms=6, label=name)
        for a, b, i in zip(x, y, ids):
            ax.annotate(
                str(i),
                (a, b),
                xytext=(off, 0),
                textcoords="offset points",
                ha="right" if off < 0 else "left",
                va="center",
                color=col,
                fontsize=9,
            )
    ax.axhline(929.85988, color=red, ls="--", lw=1.4)
    ax.set(
        xlim=(0.147, 0.333),
        ylim=(850, 987),
        xlabel="NaF mole fraction in feed",
        ylabel="Upper marker (K)",
    )
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    ax.grid(axis="y", color="#dee6ed", lw=0.6)
    ax.spines[["right", "top"]].set_visible(False)
    ax = axs[1]
    P = xy(np.eye(3))
    ax.add_patch(Polygon(P, closed=True, fill=False, edgecolor=navy, lw=1.3))
    for u in np.arange(0.2, 1, 0.2):
        for i in range(3):
            v = [P[i] * u + P[j] * (1 - u) for j in range(3) if i != j]
            ax.plot(*np.array(v).T, color="#dce4e9", lw=0.55, zorder=0)
    for v, label, dy in zip(P, ["NaF", "KF", "CsF"], [0.04, -0.06, -0.06]):
        ax.text(
            *[v[0], v[1] + dy],
            label,
            color=navy,
            ha="center",
            va="center",
            weight="bold",
        )
    for name, col, ls in [("Study38", teal, "-"), ("SP", gold, "--")]:
        poly = np.array(
            [
                xy(np.fromstring(q["vertex"], sep="/"))
                for q in read(OUT / "missing_vertices.csv")
                if q["model"] == name
                and q["lower_feeds"] == "749/752/754"
                and float(q["T_K"]) < 930
            ]
        )
        p = poly[ConvexHull(poly).vertices]
        ax.add_patch(Polygon(p, closed=True, color=col, alpha=0.12))
        ax.plot(
            *np.vstack([p, p[0]]).T,
            color=col,
            lw=1.9,
            ls=ls,
            label="Study 38" if name == "Study38" else name,
        )
    for i, j, c in [(1, 0, 0.05), (2, 1, 0.25)]:
        ax.plot(*np.vstack([P[i], P[i] + c * (P[j] - P[i])]).T, color=red, lw=4)
    ax.scatter(*P.T, c=red, s=32, label="Adopted solids", zorder=5)
    ax.scatter(
        *xy(DATA[751].x), marker="x", color=navy, s=46, label="Feed 751", zorder=6
    )
    ax.legend(loc="upper left", bbox_to_anchor=(-0.07, 1.03), frameon=False, fontsize=9)
    ax.set_aspect("equal")
    ax.set(xlim=(-0.095, 1.06), ylim=(-0.09, 0.94))
    ax.axis("off")
    fig.text(
        0.045,
        0.075,
        "Bars show the ±10 K design tolerance. The shaded regions bound possible solid compositions if IDs 749, 752 and 754",
        fontsize=9.5,
        color=navy,
    )
    fig.text(
        0.045,
        0.033,
        "are fully liquid and 751 still precipitates. They give necessary conditions only. Data from Dixon et al., Fig. 10 (2024).",
        fontsize=9.5,
        color=navy,
    )
    fig.savefig(OUT / "composition.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / "composition.png", dpi=135)


if __name__ == "__main__":
    run()
