"""Figures for the network report."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from network_groups import HERE
from loops import chain
from compare import records, evaluate, save
from asymmetry import bounds, observations

path = HERE / "results"
ink = "#163854"
teal = "#007c76"
rust = "#b64920"
blue = "#4159a2"
gray = "#627383"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.labelcolor": ink,
        "axes.titlecolor": ink,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.titleweight": "bold",
        "axes.titlesize": 10,
        "legend.frameon": False,
    }
)


def panels(h=2.8):
    fig, axes = plt.subplots(1, 2, figsize=(7.6, h), layout="constrained")
    for ax in axes:
        ax.grid(axis="y", color="#dfebed", lw=0.7)
        ax.set_axisbelow(True)
    return fig, *axes


def finish(fig, name):
    fig.savefig(path / (name + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)


def overview():
    fig, a, b = panels()
    t = np.linspace(732.9, 1360, 401)
    ids, p = records("graph8")
    p = tuple(float(v[ids.index((10, 10)), 0]) for v in p)
    rows = []
    for ax in (a, b):
        ax.set_xlabel("Temperature (K)")
    for start, stop, y, dy in [(884.0, 1083.0, 7.6575, 1.0775), (1176.0, 1360.0, 3.34837, 1.31)]:
        a.fill_between([start, stop], y - dy, y + dy, color="#deebe7")
        a.hlines(y, start, stop, color=gray, lw=1.0)
    for name, label, color, style in [
        ("edges", "Separate edges", gray, "--"),
        ("quintets", "Branching", rust, "-"),
        ("chain1", "Connected cells", teal, "-"),
    ]:
        if name == "chain1":
            g, h, c = np.array([chain(5, 1, T, p) for T in t]).T
        else:
            g, h, c, _ = evaluate(name, t, p)
        rows.extend([name, *v] for v in zip(t, g, h, c))
        assert max(g) < 0 and min(c) > 0
        print(name, "peak count", sum(np.diff(np.sign(np.diff(c))) < 0), "at", t[c.argmax()])
        a.plot(t, c, style, color=color, label=label, lw=1.9)
        b.plot(t, h / 1e3, style, color=color, lw=1.9, label=label)
    b.errorbar(
        [1176.0, 1360.0],
        [-4.65049, -4.03439],
        yerr=[0.13613, 0.19899],
        fmt="o",
        color=ink,
        capsize=4,
        ms=4,
    )
    a.set(xlim=(730, 1370), ylim=(0, 11.3), ylabel=r"Excess $C_p$ (J mol$^{-1}$ K$^{-1}$)")
    a.set_title("A   Heat capacity", loc="left")
    b.set(xlim=(1100, 1380), ylim=(-5.9, -3.65), ylabel="Mixing enthalpy (kJ/mol)")
    b.set_title("B   Absolute enthalpy", loc="left")
    b.legend(fontsize=8, loc="lower right")
    save("chain_curves", "network T G H Cp", rows)
    finish(fig, "overview")


def intervals():
    fig, a, b = panels(2.5)
    obs = observations()
    for i, (name, data) in enumerate(obs.items()):
        lo, hi = bounds([data])
        a.plot([lo, hi], [2 - i] * 2, color=[rust, teal, blue][i], lw=6, solid_capstyle="round")
    a.axvline(0.0837357652, color=ink, ls=":", lw=1.1)
    a.set(
        yticks=[0, 1, 2],
        yticklabels=["1360 K", "1176 K", "1121 K"],
        ylim=(-0.6, 2.6),
        xlim=(-0.55, 0.21),
        xlabel="Admissible asymmetry",
    )
    a.set_title("A   Original uncertainty scales", loc="left")
    for gs, c, txt in (
        ([obs["H1121"]], rust, "1121 K"),
        (list(obs.values())[1:], teal, "1176 and 1360 K"),
    ):
        x = np.linspace(1, 1.7, 141)
        lo, hi = np.array([bounds(gs, v) for v in x]).T
        b.fill_between(x, lo, hi, alpha=0.19, color=c, label=txt)
        b.plot(x, lo if c == teal else hi, color=c)
    b.axvline(1.39592, color=gray, lw=1.0, ls=":")
    b.set(
        xlabel="Multiplier on reported scales",
        ylabel="Asymmetry",
        xlim=(1, 1.7),
        ylim=(-0.31, 0.26),
    )
    b.set_title("B   When the intervals overlap", loc="left")
    b.legend(fontsize=8, loc="lower right")
    finish(fig, "intervals")


if __name__ == "__main__":
    overview()
    intervals()
