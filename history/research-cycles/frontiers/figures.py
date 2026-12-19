"""Create two figures from the verified design and cross-source results."""

from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
data = here / "results" / "forecast"
ink = "#162F47"
teal = "#00796D"
gold = "#C25925"
gray = "#52697A"
mpl.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.edgecolor": "#8EA1AE",
        "xtick.color": gray,
        "ytick.color": gray,
        "pdf.fonttype": 42,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 11,
    }
)


def save(f, n):
    for t in ["png", "pdf"]:
        f.savefig(
            here / (n + "." + t),
            dpi=170,
            facecolor="white",
            metadata={"CreationDate": None, "ModDate": None} if t == "pdf" else None,
        )
    plt.close(f)


def fig1():
    d = pd.read_csv(data / "decision_checked.csv")
    c = pd.read_csv(data / "decision_curve.csv")
    held = pd.read_csv(data / "design_predict24.csv").sort_values("x")
    f, (a, b) = plt.subplots(
        1, 2, figsize=(10.5, 4), gridspec_kw={"width_ratios": [1.24, 1]}
    )
    f.subplots_adjust(left=0.082, right=0.975, top=0.85, bottom=0.172, wspace=0.28)
    a.set_title("A   One stable liquid fits the inputs")
    a.set_xlabel("LiCl mole fraction")
    a.set_ylabel("Final melting temperature (K)")
    a.plot(c.x, c.t, c=gray, lw=1.7, zorder=1, label="Feasible curve")
    for s, marker, color, txt in [
        ("input", "o", ink, "7 inputs"),
        ("predicted", "D", teal, "7 held readings"),
    ]:
        p = d[d.use == s]
        a.scatter(
            p.x,
            p.obs,
            marker=marker,
            c=color,
            edgecolors="white",
            lw=0.7,
            s=41,
            zorder=2,
            label=txt,
        )
    a.set(xlim=(0, 1), ylim=(590, 1070), yticks=range(600, 1100, 100))
    a.legend(
        loc="upper right", frameon=False, fontsize=9, borderpad=0.05, handlelength=1.6
    )
    b.set_title("B   All seven bounds clear 10 K")
    b.set_xlabel("Absolute temperature error (K)")
    b.set_ylabel("Held LiCl mole fraction")
    y = np.arange(len(held))
    b.set_yticks(y, labels=[f"{u:.4f}".rstrip("0") for u in held.x])
    b.set(xlim=(0, 11), ylim=(-0.7, 6.7))
    b.axvspan(0, 2, facecolor="#e5f3f1")
    b.axvline(10, color=gold, linestyle="--", lw=1.2)
    b.hlines(y, 0, held.max_measurement_error, color="#9cb2bf", lw=2)
    b.scatter(held.max_measurement_error, y, c=ink, marker="|", s=112, lw=2)
    b.scatter(abs(held.error), y, c=teal, s=34, zorder=3)
    b.text(0.01, 0.01, "", transform=b.transAxes)
    for i, r in enumerate(held.itertuples()):
        b.text(
            r.max_measurement_error + 0.2,
            i,
            f"{r.max_measurement_error:.2f}",
            va="center",
            color=gray,
            fontsize=8.5,
        )
    save(f, "design")


def fig2():
    g = pd.read_csv(data / "every_checked.csv")
    h = pd.read_csv(data / "across.csv")
    f, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4))
    f.subplots_adjust(left=0.078, right=0.98, top=0.85, bottom=0.172, wspace=0.26)
    a.set_title("A   Which omissions are unsafe?")
    a.axhline(10, c=gold, lw=1.2, ls="--")
    for L, marker, co in [(24, "o", ink), (17, "s", teal)]:
        q = g[g.L == L].sort_values("x")
        a.scatter(
            q.x, q.max_measurement_error, c=co, s=31, label=f"L = {L}", marker=marker
        )
    for x in [0.30, 0.40]:
        a.text(x, 13.45, f"{x:.2f}", ha="center", fontsize=9, color=ink)
    a.set(
        xlabel="Omitted LiCl mole fraction",
        ylabel="Bound including reading error (K)",
        ylim=(0, 14.6),
        xlim=(0, 1),
    )
    a.legend(loc="upper right", frameon=False, fontsize=9)
    b.set_title("B   Transfer depends on the source")
    b.axhspan(-10, 10, facecolor="#e5f3f1")
    b.axhline(0, lw=0.8, c=gray)
    for lab, marker, co, tag in [
        ("SP_ref33", "o", teal, "SP ref. 33"),
        ("SP_ref88", "^", gold, "SP ref. 88"),
    ]:
        v = h[h.source == lab]
        b.scatter(
            v.x,
            v.error,
            marker=marker,
            color=co,
            label=tag,
            s=39,
            edgecolors="white",
            linewidth=0.6,
        )
    b.set(
        xlabel="Historical LiCl mole fraction",
        ylabel="Prediction − marker (K)",
        xlim=(0, 1),
        ylim=(-12, 31),
    )
    b.legend(loc="upper left", frameon=False, fontsize=9)
    b.annotate("27.54 K", (0.6022, 27.54), (0.68, 26.5), color=gold, fontsize=9)
    save(f, "limits")


if __name__ == "__main__":
    fig1()
    fig2()
