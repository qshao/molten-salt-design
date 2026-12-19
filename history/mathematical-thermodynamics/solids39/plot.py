"""Plot thermal intervals and predicted equilibrium fraction, separate from raw scores."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from equilibrium import HERE
from verify39 import data

ink, green, fire, mute = "#16324f", "#007c74", "#b74d24", "#72869a"
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#b8c6d0",
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
    }
)
fig = plt.figure(figsize=(11, 7))
fig.text(0.065, 0.93, "MOLTEN SALTS    /    STUDY 39", color=green, weight="bold")
fig.text(
    0.065,
    0.855,
    "A reported arrest can fall inside a freezing interval",
    fontsize=19,
    weight="bold",
)
fig.text(
    0.065,
    0.8,
    "All calculations retain the Study 38 liquid. The three published temperatures have reported widths of ±10 K.",
)
ax = fig.add_axes([0.185, 0.54, 0.747, 0.195])
ax.axvspan(-10, 10, color="#fbe7d6")
ax.axvline(0, c=fire, lw=1)
for j, r in enumerate([r for r in data("events") if r["id"] in ["522", "523", "524"]]):
    a, b = float(r["err_lo"]), float(r["err_hi"])
    ax.plot([a, b], [j, j], lw=2.5, c="#b5c3cd")
    for x, c, marker, dx, ha, lab in [
        (a, green, "o", -1.8, "right", "Solidus"),
        (b, ink, "D", 1.8, "left", "Liquidus"),
    ]:
        ax.scatter(
            x, j, c=c, marker=marker, s=65, label=lab if j == 0 else None, zorder=3
        )
        ax.text(x + dx, j, f"{x:+.1f}", ha=ha, va="center", color=c, weight="bold")
ax.set(
    yticks=range(3),
    yticklabels=["LiF–NaF–RbF", "LiF–KF–RbF", "NaF–KF–RbF"],
    ylim=(2.5, -0.5),
    xlim=(-53, 73),
    xlabel="Calculated temperature minus reported arrest  (K)",
)
ax.tick_params(axis="y", length=0, pad=12)
ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 1), ncol=2)
ax = fig.add_axes([0.105, 0.112, 0.49, 0.265])
ax.axvspan(884.15, 904.15, color="#fbe7d6")
ax.axvline(894.15, lw=1, color=fire)
ax.set(
    xlim=(881, 961),
    ylim=(-3, 105),
    xlabel="Temperature  (K)",
    ylabel="Liquid fraction  (%)",
)
ax.set_title("NaF–KF–RbF at 21 / 5 / 74 mol%", loc="left", weight="bold")
for tag, c, ls in [("joint", mute, "--"), ("K+R", green, "-")]:
    rows = [r for r in data("paths") if r["model"] == tag]
    ax.plot(
        [961] + [float(r["T"]) for r in rows] + [881],
        [100] + [100 * float(r["f_liq"]) for r in rows] + [0],
        color=c,
        lw=2.1,
        ls=ls,
    )
    if tag == "K+R":
        for r in rows:
            if r["event"]:
                ax.scatter(float(r["T"]), float(r["f_liq"]) * 100, c=c, s=25, zorder=4)
fig.text(0.64, 0.354, "Cooling from the liquid", fontsize=12, weight="bold")
for i, (t, msg) in enumerate(
    [
        ("954.27 K", "First K–Rb solid"),
        ("906.15 K", "NaF appears with 67% liquid"),
        ("899.98 K", "Last liquid disappears"),
    ]
):
    fig.text(0.64, 0.30 - i * 0.043, t, color=green, weight="bold")
    fig.text(0.73, 0.30 - i * 0.043, msg)
fig.text(
    0.64,
    0.14,
    "The dashed curve allows Na in the mixed solid.\nOrange shading marks the reported interval.\nThe curves are equilibrium predictions.",
    linespacing=1.45,
    va="top",
)
fig.savefig(HERE / "freezing.png", dpi=135)
p = plt.figure(figsize=(11, 7))
p.text(0.065, 0.93, "MOLTEN SALTS    /    STUDY 39", color=green, weight="bold")
p.text(
    0.065,
    0.855,
    "The same solid term helps one endpoint and hurts another",
    fontsize=18,
    weight="bold",
)
p.text(
    0.065,
    0.794,
    "Each bar is an equilibrium freezing interval. Orange bands mark the reported temperatures and widths.",
)
for j, (salt, i, t, lo, hi) in enumerate(
    [("LiF–KF–RbF", 523, 713.15, 655, 815), ("NaF–KF–RbF", 524, 894.15, 875, 970)]
):
    ax = p.add_axes([0.155, 0.53 - 0.275 * j, 0.765, 0.155])
    ax.set_title(salt, loc="left", fontsize=12, weight="bold")
    ax.axvspan(t - 10, t + 10, color="#fbe7d6")
    ax.axvline(t, c=fire, lw=1)
    for k, r in enumerate([v for v in data("transfer") if int(v["id"]) == i]):
        a, b = float(r["solidus"]), float(r["liquidus"])
        color = green if k else ink
        ax.plot([a, b], [k, k], lw=3, c=color)
        for x, mark in [(a, "o"), (b, "D")]:
            ax.scatter(x, k, c=color, marker=mark, s=54)
            ax.text(x, k - 0.26, f"{x:.1f}", ha="center", color=color, weight="bold")
    ax.set(
        ylim=(1.42, -0.67),
        xlim=(lo, hi),
        yticks=[0, 1],
        yticklabels=["Original", "Two contacts"],
    )
    ax.tick_params(axis="y", length=0, pad=10)
    if j:
        ax.set_xlabel("Temperature  (K)")
p.text(
    0.065,
    0.113,
    "The three solidus errors have RMS 6.74 K with the added term. The maximum liquidus error rises to 82.38 K.",
    weight="bold",
)
p.text(
    0.065,
    0.066,
    "The third mixture, LiF–NaF–RbF, contains no KF and stays unchanged. The historical eutectic assignments remain unresolved.",
)
with PdfPages(HERE / "freezing.pdf", metadata={"CreationDate": None}) as pdf:
    pdf.savefig(fig)
    pdf.savefig(p)
