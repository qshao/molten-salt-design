from pathlib import Path
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent.parent
p = root / "cycle9/results"
navy = "#162f47"
green = "#006e68"
red = "#b34226"
grey = "#91a1b1"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": navy,
        "axes.labelcolor": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": grey,
        "xtick.color": navy,
        "ytick.color": navy,
    }
)
fig, (a, b) = plt.subplots(
    1, 2, figsize=(13.5, 5.9), gridspec_kw={"width_ratios": [1.1, 1]}
)
fig.subplots_adjust(left=0.12, right=0.98, bottom=0.22, top=0.755, wspace=0.38)
fig.text(
    0.04,
    0.907,
    "Smaller historical errors did not transfer to withheld salts",
    weight="bold",
    fontsize=19,
)
fig.text(
    0.04,
    0.841,
    "Molten halides    /    Cycles 7–9    /    391 recorded temperatures across 34 systems",
    fontsize=11,
)
a.set_title("A    Maximum absolute error (K)", loc="left", weight="bold", fontsize=11)
held = (
    pd.read_csv(p / "diagnostic/held.csv").query("method=='guarded'").set_index("axis")
)
full = pd.read_csv(p / "scores.csv").query("panel=='full'").set_index("model")
v = full.loc["study38", "peak_K"]
peaks = [v, full.loc["archive_both_log2_half", "peak_K"]] + held.loc[
    ["system", "source", "halide"], "peak_K"
].to_list()
a.barh(range(5), peaks, color=[navy, green, red, red, red], height=0.55)
a.axvline(v, color=navy, ls=":", lw=1.1)
a.axvline(10, color=green, ls="--", lw=1.2)
a.set_yticks(
    range(5),
    [
        "Study 38",
        "Historical search",
        "Hold out system",
        "Hold out source",
        "Hold out halide",
    ],
)
a.invert_yaxis()
a.set_xlim(0, 88)
for j, y in enumerate(peaks):
    a.text(y + 1, j, f"{y:.2f}", va="center", fontsize=10)
b.set_title("B    Rb-rich liquid at 904.15 K", loc="left", weight="bold", fontsize=11)
d = pd.read_csv(root / "cycle8/results/corners.csv").query("T==904.15 and z<=0.05")
for k, label, c in [
    ("V12", "V12 parent", navy),
    ("V_free4", "Independent, 4", red),
    ("V_apart4", "Separated, 4", "#be861d"),
    ("V_apartHalf", "Separated, 4 at half density", green),
]:
    r = d[d.model == k]
    b.plot(r.z * 100, r.relative_min, "o-", lw=1.5, ms=3.5, color=c, label=label)
b.axhspan(-0.58, 0, color="#fceee9")
b.axhline(0, lw=0.8, color=red)
b.set_ylim(-0.58, 2.18)
b.set_xlim(0, 5)
b.set_xlabel("NaF and KF, each (mol%)   ·   balance RbF")
b.set_ylabel("Minimum curvature relative to ideal")
b.legend(
    frameon=False,
    loc="upper left",
    fontsize=9,
    ncol=2,
    columnspacing=0.8,
    handlelength=1.4,
)
fig.text(
    0.04,
    0.081,
    "A   The dashed line marks the strict 10 K target. The diagnostic search exceeds the ten-choice budget.",
    fontsize=10,
)
fig.text(
    0.04,
    0.038,
    "B   Negative curvature excludes a stable homogeneous liquid. Lines connect sampled states. The Rb-rich cut is separate from the measured feed.",
    fontsize=10,
)
fig.savefig(p / "comparison.pdf", metadata={"CreationDate": None})
fig.savefig(p / "comparison.png", dpi=145)
