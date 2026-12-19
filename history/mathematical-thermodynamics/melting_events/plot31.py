import numpy as np
import matplotlib.pyplot as plt
from checks31 import data, HERE
from phase31 import analyze, EXACT, samples

ink = "#153952"
teal = "#007963"
rust = "#ae481c"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.edgecolor": "#b5c7d1",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "pdf.fonttype": 42,
    }
)


def put(fig, key):
    fig.savefig(
        HERE / "results" / (key + ".pdf"),
        pad_inches=0.04,
        bbox_inches="tight",
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)


def cooling():
    fig, ax = plt.subplots(figsize=(7, 2.7), layout="constrained")
    t = np.linspace(717, 752, 280)
    fs = np.loadtxt(HERE / "inputs/factsage.csv", delimiter=",", skiprows=1)
    ax.plot(
        t,
        np.interp(t, fs[:, 0] + 273.15, fs[:, 4], right=analyze(EXACT)[3]),
        c=ink,
        ls="--",
        label="FactSage, published curve",
    )
    v = np.array(
        [
            [float(q["T"]), analyze(EXACT)[3] / float(q["mass"])]
            for q in data("path")
            if q["model"] == "combined_3" and q["batch"] == "INL"
        ]
    )
    ax.plot(v[:, 0], v[:, 1], color=teal, lw=2, label="Three Cs contacts or more")
    s = samples()
    a, b = np.stack(list(s.values()), axis=1)
    ax.errorbar(
        list(s),
        a[:, -1],
        yerr=b[:, -1],
        fmt="o",
        ms=4.5,
        capsize=3,
        color=rust,
        label="Sampled liquid, INL Fig. 12",
    )
    ax.set(
        xlim=(717, 752.5),
        ylim=(8, 16.2),
        xlabel="Temperature (K)",
        ylabel="Elemental Cs in liquid (wt%)",
    )
    ax.legend(frameon=False, loc="upper right")
    ax.grid(axis="y", color="#e2ebee")
    put(fig, "cooling")


def melt():
    fig, ax = plt.subplots(figsize=(7, 2.62), layout="constrained")
    for key, name, tone in [
        ("trace", "Trace reference", ink),
        ("combined_3", "Three Cs contacts or more", teal),
        ("combined", "Always active", rust),
    ]:
        v = np.array(
            [
                [float(q["T"]), 100 * float(q["mass"])]
                for q in data("path")
                if q["model"] == key and q["batch"] == "INL"
            ]
        )
        ax.plot(
            np.r_[615, v[0, 0], v[:, 0]],
            np.r_[0, 0, v[:, 1]],
            color=tone,
            lw=1.7,
            label=name,
        )
    for t, label in [(651.75, "Extrapolated onset"), (661.92, "1 K/min peak")]:
        ax.axvline(t, color="#677e8c", lw=0.9, ls=":")
        ax.text(t + 0.6, 54, label, rotation=90, va="bottom", fontsize=8)
    ax.set(
        xlim=(615, 742),
        ylim=(-2, 104),
        xlabel="Temperature (K)",
        ylabel="Predicted liquid mass (%)",
    )
    ax.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.17),
        ncol=3,
        fontsize=8,
    )
    put(fig, "melt")


if __name__ == "__main__":
    cooling()
    melt()
