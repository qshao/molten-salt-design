"""Reconstruct activity intervals and finite isothermal response from saturation."""

import numpy as np
import pandas as pd
from analysis import l, R, LIQUIDS, OUT
from bounds import minimum, window
from stability import capacity, criterion
from figures import setup, save, plt, green, ink, red

obs = pd.read_csv(OUT / "order_decisions.csv", dtype={"id": str})

allrows, limits, averages = [], [], []
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.95), sharey=True)
for k, ax, letter in zip(["NR-F", "NC-F"], axes, "AB"):
    p = LIQUIDS[k]
    c, t = p["x_e"], p["T_e"]
    for i in [0, 1]:
        integral, _, _ = capacity(k, i, False)
        for group in ["ordered", "included_in_article", "included_with_SP_diagram"]:
            if k == "NR-F" and group == "included_with_SP_diagram":
                continue
            rows = obs[(obs.system == k) & obs[group]]
            for tol in [5, 10, 15, 20, 30]:
                m, nodes = minimum(k, i, rows, tol, False)
                if m is None:
                    continue
                v = pd.DataFrame(nodes)
                margin, _, _, path = criterion(
                    v.lo, v.hi, [integral(v.y.iloc[0], y) for y in v.y]
                )
                limits.append(
                    dict(
                        system=k,
                        salt=p["salts"][i],
                        source=group,
                        tol=tol,
                        margin=margin,
                        minimum_variation=2 * R * m if path is not None else np.nan,
                    )
                )
                if group != "ordered" or tol != 10:
                    continue
                assert margin > 0
                v["path"] = path
                if i:
                    assert m == 0
                    allrows.append(v)
                    continue

                def logactivity(x):
                    h, s = (l.poly(p[prop], l.Jet(x, 1)) for prop in ("H", "S"))
                    return (
                        np.log(x)
                        + ((h.v + (1 - x) * h.d) / t - s.v - (1 - x) * s.d) / R
                    )

                assert np.isclose(v.lo.max(), m)
                active = v.loc[v.lo.idxmax()]
                assert active.id == ("O6" if k == "NR-F" else "55")
                for a, b in zip(list(v.itertuples()), list(v.itertuples())[1:]):
                    ref = logactivity(b.y) - logactivity(a.y)
                    span = np.log(b.y / a.y)
                    averages.append(
                        dict(
                            system=k,
                            left=a.id,
                            right=b.id,
                            x1=a.y,
                            x2=b.y,
                            lower=(ref + b.lo - a.hi) / span,
                            SP=ref / span,
                            upper=(ref + b.hi - a.lo) / span,
                        )
                    )
                r = rows.set_index("id")
                v["central"] = [
                    0
                    if j in ["pure", "e"]
                    else window(k, 0, y, r.at[j, "observed"], False)
                    for j, y in zip(v.id, v.y)
                ]
                allrows.append(v)
                print(k, active.y, m, 100 * np.expm1(m), R * m)
                setup(
                    ax,
                    letter + "   " + "–".join(p["salts"]),
                    "Mole fraction of NaF",
                    "Change in NaF activity (%)" if k == "NR-F" else "",
                )
                ax.axhline(0, color=ink, lw=0.85)
                ax.axvline(c, color=ink, lw=0.9, ls=":")
                ax.scatter([c, 1], [0, 0], color=ink, marker="s", s=23, zorder=5)
                for u in list(v.itertuples())[1:-1]:
                    col = red if u.id == active.id else ink
                    lo, mid, hi = 100 * np.expm1([u.lo, u.central, u.hi])
                    ax.vlines(u.y, lo, hi, color=col, lw=1.3)
                    ax.scatter([u.y] * 2, [lo, hi], marker="_", color=col, s=30)
                    ax.scatter(
                        u.y,
                        mid,
                        edgecolor=col,
                        facecolor="white",
                        s=27,
                        zorder=4,
                        marker={"ORNL": "^", "Holm": "o", "Lipkina": "D"}[
                            r.at[u.id, "study"]
                        ],
                    )
                ax.text(
                    1.0,
                    1.042,
                    f"+{100 * np.expm1(m):.2f}%",
                    transform=ax.transAxes,
                    ha="right",
                    va="bottom",
                    color=red,
                    weight="bold",
                    fontsize=10,
                )
                ax.set(
                    xlim=(0.2, 1.035),
                    ylim=(-6, 21),
                    xticks=[0.2, 0.4, 0.6, 0.8, 1],
                    yticks=[-5, 0, 5, 10, 15, 20],
                )

from matplotlib.lines import Line2D

fig.legend(
    handles=[
        Line2D([], [], marker=m, ls="none", mec=ink, mfc="white", label=label)
        for m, label in [("^", "Oak Ridge"), ("o", "Holm"), ("D", "Lipkina et al.")]
    ],
    loc="lower center",
    ncol=3,
    frameon=False,
)
fig.subplots_adjust(wspace=0.09, bottom=0.28)
save(fig, "activity_limits")
pd.concat(allrows).to_csv(OUT / "selected_intervals.csv", index=False)
v = pd.DataFrame(limits)
v.to_csv(OUT / "selected_variation.csv", index=False)
avg = pd.DataFrame(averages)
avg.to_csv(OUT / "selected_factors.csv", index=False)
assert np.allclose(avg.lower.iloc[:3:2], [2.28076, 0.731], atol=0.0001)
assert np.isclose(avg.upper.iloc[1], 0.72342543)
assert np.allclose(
    v.query("source=='ordered' and tol==10").minimum_variation,
    [1.617736, 0, 1.389154, 0],
    atol=1e-6,
)

heat = pd.read_csv(OUT / "molecular_cp.csv")
pred = pd.read_csv(OUT / "molecular_cp_curve.csv")
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3), layout="constrained")
for j, ax in enumerate(axes):
    setup(
        ax,
        ["A   Measured range", "B   Predicted maximum at 959 K"][j],
        "Temperature (K)",
        "Heat capacity (J/(mol K))" if not j else "",
    )
    ax.plot(pred["T"], pred.Cp, c=green)
    ax.errorbar(
        heat["T"],
        heat.obs,
        yerr=heat.sd,
        fmt="o",
        ms=4,
        mfc="white",
        color=ink,
        capsize=3,
        lw=1.1,
    )
axes[0].set(xlim=(690, 810), ylim=(60, 67))
axes[1].set(xlim=(630, 1100), ylim=(55, 107))
axes[1].axvspan(698.15, 803.15, alpha=0.09, color=ink)

save(fig, "calorimetry")
