"""Show the implications of the liquidus at one fixed bath composition."""
from figures import D, ink, green, red, plt, pd, save

df = pd.read_csv(D / "literature/temperatures.csv", dtype={"id": str})
point = df[(df.panel == "ordered") & (df.id == "55")].set_index("model")
bath = 1130
items = [
    ("Lipkina et al. (2022), upper DSC event", point.at["SP", "T_K"], "D"),
    ("DFT-SEAM (ours)", point.at["DFT-informed", "calculated_K"], "o"),
    ("Lipkina et al. (2022), calculated", point.at["Lipkina 2022", "calculated_K"], "o"),
    ("Sangster–Pelton", point.at["SP", "calculated_K"], "o"),
]
fig, ax = plt.subplots(figsize=(7.6, 3.3))
ax.set_xlim(1095, 1153)
ax.set_ylim(-0.58, 3.6)
ax.axvline(bath, ls="--", lw=1.15, color=ink)
ax.spines.left.set_visible(False)
ax.tick_params(axis="y", length=0, pad=9)
ax.set_yticks([3, 2, 1, 0], [item[0] for item in items])
for y, (_, T, marker) in zip(range(3, -1, -1), items):
    color = red if T > bath else green
    ax.hlines(y, bath, T, lw=2.3, color=color)
    ax.scatter(T, y, color=color, marker=marker, s=48, zorder=4)
    offset = 1.7 if T > bath else -1.7
    ax.text(T + offset, y, f"{T:.0f}", va="center", ha="left" if T > bath else "right",
            color=color, weight="bold")
ax.set_xlabel("Liquidus temperature (K)")
ax.text(1110, 3.65, "Liquid", ha="center", color=green, weight="bold")
ax.text(1142, 3.65, "Liquid + NaF(s)", ha="center", color=red, weight="bold")
fig.text(0.50, 1.04, "Will NaF crystallize at 1130 K?", ha="center", fontsize=15, weight="bold")
fig.text(0.50, 0.946, "NaF–CsF at 58.79 mol% NaF   |   Dashed line marks the bath temperature",
         ha="center", fontsize=10)
fig.text(0.50, -0.16, "The upper DSC event is interpreted as final melting. The two-phase calculation gives 2.78 mol% solid.",
         ha="center", fontsize=9.5)
fig.subplots_adjust(left=0.41, right=0.99)
save(fig, "graphical")
