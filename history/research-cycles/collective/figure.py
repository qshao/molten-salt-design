"""Rebuild the diagnostic comparison from the reduced inputs."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from analyse import INPUT, OUTPUT, MATH, S, M, ps
from capacity import U, Y, R, parent, field


def plot():
    teal, red, ink, gold = "#087e78", "#b54828", "#162c43", "#bd882e"
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.titleweight": "bold",
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.8, 4.15), layout="constrained")
    f = pd.read_csv(INPUT / "cp135.csv").query('salt=="FLiNaK" and T_C>=580')
    anl = pd.read_csv(MATH / "coordination_response/inputs/anl2020.csv")
    a.fill_between(
        f.T_C,
        f["mean"] - f.sd_population,
        f["mean"] + f.sd_population,
        color=teal,
        alpha=0.16,
    )
    a.plot(f.T_C, f["mean"], color=teal, lw=2, label="Group 135, mean ± 1 run SD")
    a.plot(
        anl.T_C,
        anl[["S2", "S3"]].mean(axis=1),
        "o-",
        color=red,
        label="Argonne 2020, mean",
    )
    s, halide, names, x, _ = S["FLiNaK"]
    x = np.array(x)
    mass = x @ np.array([M[k] for k in names])
    cp = (
        pd.read_csv(MATH / "overlap36/inputs/janaf.csv")
        .set_index("salt")
        .loc[names, "Cpl"]
        .values
    )
    for k, m in ps.controls().items():
        y = [(x @ cp + m.state(s, halide, x, t + 273.15).cp) / mass for t in f.T_C]
        a.plot(
            f.T_C,
            y,
            "--",
            color=ink if k == "study38" else gold,
            label="Study 38" if k == "study38" else "Project SP",
        )
    a.set(
        title="FLiNaK  |  Which source favors which model?",
        xlabel="Temperature (°C)",
        ylabel="Heat capacity (J g⁻¹ K⁻¹)",
        ylim=(1.46, 2.04),
    )
    a.legend(loc="upper left", ncol=2, fontsize=8, frameon=False)
    cases = pd.read_csv(OUTPUT / "capacity.csv")
    labels = ["Study 38", "Shared ¼", "Shared ½", "Residual ¼", "Residual ½"]
    for i, (label, c) in enumerate(zip(labels, cases.itertuples())):
        b.scatter(c.drive15, c.drive751, s=50, color=[ink, teal, teal, red, red][i])
        off = [(10, -18), (6, -14), (6, 9), (-112, -24), (12, 18)][i]
        b.annotate(
            label,
            (c.drive15, c.drive751),
            xytext=off,
            textcoords="offset points",
            fontsize=9,
            arrowprops=dict(arrowstyle="-", color="0.6") if i in [0, 3, 4] else None,
        )
    b.fill_between([-720, 0], 0, 530, color=teal, alpha=0.16)
    b.text(-665, 185, "Required region", color=teal, weight="bold")
    b.axhline(0, color="0.65", lw=1)
    b.axvline(0, color="0.65", lw=1)
    b.set(
        title="NaF–KF–CsF  |  Both signs must pass",
        xlim=(-720, 800),
        ylim=(-2770, 530),
        xlabel="Maximum crystal drive at 15, 861.20 K (J/mol)",
        ylabel="Maximum drive at 751, 937.67 K (J/mol)",
    )
    fig.savefig(OUTPUT / "comparison.png", dpi=170)
    fig.savefig(OUTPUT / "comparison.pdf", metadata={"CreationDate": None})


def radial():
    # Integrate independently on the straight line from Y to the pure NaF vertex.
    # Ideal part analytically. Gauss nodes stay away from x_i = 0.
    e = np.array([1.0, 0.0, 0.0])
    diff = e - Y
    total = []
    for count in (24, 48):
        nodes, weights = np.polynomial.legendre.leggauss(count)
        excess = 0.0
        for h, w in zip((nodes + 1) / 2, weights / 2):
            x = Y + h * diff
            excess += w * (1 - h) * (diff @ parent.state("NKC", "F", x, U).h @ diff)
        total.append(excess - R * U * np.log(Y[0]))
    target = -parent("NKC", "F", Y, U)[0]
    np.testing.assert_allclose(total, target, rtol=1e-7)
    ref = pd.read_csv(OUTPUT / "capacity.csv").iloc[0]
    span = np.ptp(field("NKC", "F")[1])
    pd.DataFrame(
        [
            dict(
                weighted_parent_Jmol=target,
                quadrature_Jmol=total[-1],
                minimum_fraction_removed=-ref.drive751 / target,
                span_Jmol=span,
                raw_ceiling=np.sinh(span / (4 * R * U)) ** 2,
            )
        ]
    ).to_csv(OUTPUT / "radial.csv", index=False)


if __name__ == "__main__":
    radial()
    plot()
