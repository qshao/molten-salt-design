"""Draw the two comparisons from the archived numerical tables."""

import matplotlib.pyplot as plt
from network34 import read, HERE

ink = "#16374d"
sea = "#007568"
rust = "#b34d22"
grey = "#536778"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#a0b2bf",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "xtick.color": grey,
        "ytick.color": grey,
        "text.color": ink,
        "axes.titlecolor": ink,
        "axes.titleweight": "bold",
        "pdf.fonttype": 42,
    }
)


def finish(fig, name):
    fig.savefig(
        HERE / "results" / (name + ".pdf"),
        metadata={"CreationDate": None, "ModDate": None},
        bbox_inches="tight",
        pad_inches=0.05,
    )
    plt.close(fig)


def folds():
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.7))
    for ax, split, title in zip(
        axs, ["curve", "system"], ["Withhold one curve", "Withhold one ternary"]
    ):
        z = [
            r
            for r in read("scores")
            if r["cut"] == "S5" and r["policy"] == "pooled" and r["split"] == split
        ]
        for r in z[::-1]:
            key = r["mode"]
            color, shape, name = {
                "mean": (ink, "v", "Mean weight"),
                "physical": (rust, "D", "Physical assignment"),
                "equal": (sea, "s", "Equal weights"),
            }.get(key, ("#9baebe", "o", "Shuffled"))
            ax.scatter(
                float(r["rms"]),
                float(r["peak"]),
                color=color,
                marker=shape,
                s=46,
                edgecolor="white",
                lw=0.6,
                label=name,
            )
        ax.axhline(62.85177, color=grey, lw=0.8, ls="--")
        ax.axvline(20.46099, color=grey, lw=0.8, ls="--")
        ax.plot(20.46099, 62.85177, marker="x", color=ink, ms=7, mew=1.7, label="Trace")
        ax.set_title(title, loc="left", pad=9)
        ax.set_xlabel("RMS error (K)")
        ax.set_xlim(20.2, 22.49)
        ax.set_ylim(58.5, 65)
        ax.set_xticks([20.5, 21, 21.5, 22])
    axs[0].set_ylabel("Worst absolute error (K)")
    fig.subplots_adjust(wspace=0.24)
    handles, labels = axs[0].get_legend_handles_labels()
    guide = dict(zip(labels, handles))
    fig.legend(
        guide.values(),
        guide.keys(),
        ncol=5,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.09),
        frameon=False,
        fontsize=8.4,
    )
    finish(fig, "holdouts")


def edge():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.25, 2.8))
    for r, marker, col in zip(read("near40"), ["o", "s"], [rust, ink]):
        x, a, b, y, c, d = [
            float(r[k]) for k in ("x", "x_min", "x_max", "T", "T_min", "T_max")
        ]
        ax.errorbar(
            x,
            y,
            xerr=[[x - a], [b - x]],
            yerr=[[y - c], [d - y]],
            fmt=marker,
            ms=5.3,
            color=col,
            capsize=3,
            lw=1.2,
        )
        ax.annotate(
            f"{y:.1f} K",
            (x, y),
            xytext=(0, 9 if marker == "o" else -16),
            textcoords="offset points",
            ha="center",
            color=col,
        )
    ax.set(
        title="NaF–CsF near 40 mol% NaF",
        xlabel="NaF mole fraction",
        ylabel="Liquidus marker (K)",
        ylim=(972, 1055),
        xlim=(0.396, 0.404),
    )
    ax.set_xticks([0.397, 0.4, 0.403])
    rows = [r for r in read("panels") if r["panel"] == "10c" and r["name"] == "SP_0"]
    bx.scatter(
        [float(r["fraction"]) for r in rows],
        [float(r["T"]) for r in rows],
        color=ink,
        s=16,
        label="Markers",
    )
    for name, lab, color, ls in [
        ("SP_0", "Trace", ink, "-"),
        ("SP_42", "Symbolic", rust, "--"),
        ("zero_trans_screen_0", "Entropy", sea, "-"),
    ]:
        line = [
            r for r in read("sections") if r["name"] == name and r["panel"] == "10c"
        ]
        bx.plot(
            [float(r["fraction"]) for r in line],
            [float(r["T"]) for r in line],
            lw=1.6,
            ls=ls,
            color=color,
            label=lab,
        )
    bx.set(
        title="NaF–KF–CsF at 42 mol% NaF",
        xlabel="CsF mole fraction",
        ylabel="Liquidus (K)",
        ylim=(991, 1045),
    )
    bx.legend(loc="upper left", frameon=False, fontsize=8)
    for k in (ax, bx):
        k.grid(axis="y", lw=0.5, color="#dde4eb")
        k.set_axisbelow(True)
        k.title.set_fontsize(9.4)
    fig.subplots_adjust(wspace=0.44)
    finish(fig, "binary")


if __name__ == "__main__":
    folds()
    edge()
