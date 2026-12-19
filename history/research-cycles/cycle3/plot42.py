"""Four-page summary made from the archived event scores and new predictions."""

import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from context42 import OUT, PREV, read
from path42 import records

N = "#132F45"
G = "#006D67"
C = "#BA4726"
Y = "#E5B254"
B = "#366B9B"
T = "#506574"
L = "#DDE6EA"
P = "#E4F4F1"
mpl.rcParams.update(
    {
        "text.color": N,
        "axes.labelcolor": T,
        "axes.titlecolor": N,
        "xtick.color": T,
        "ytick.color": T,
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.titlepad": 13,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": L,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "mathtext.fontset": "dejavusans",
    }
)


def page(n, name, title, sub, foot):
    f = plt.figure(figsize=(11, 8.5))

    def text(x, y, s, sz=11, color=N, **k):
        f.text(x, y, s, color=color, fontsize=sz, **k)

    text(0.065, 0.937, "MOLTEN HALIDES     /     " + name.upper(), 10, G, weight="bold")
    text(0.935, 0.937, f"18 DEC 2026      •      {n} / 4", 9, T, ha="right")
    text(0.065, 0.873, title, 22, weight="bold")
    text(0.065, 0.829, sub, 11, T)
    text(0.065, 0.045, foot, 8, T)
    return f, text


def ax(f, x, y, w, h, title, axis="y"):
    a = f.add_axes((x, y, w, h))
    a.set_title(title, loc="left")
    a.set_axisbelow(True)
    a.grid(axis=axis, color=L, linewidth=0.7)
    return a


def finish(f, p):
    p.savefig(f)
    plt.close(f)


def dat(s):
    return read(OUT / (s + ".csv"))


def col(q, k):
    return np.array([float(i[k]) for i in q])


def page1(p):
    f, t = page(
        1,
        "Three cycles",
        "The largest errors still set the limit",
        "Every eligible error must be strictly below 10 K. Study 38 remains the reference across 34 salt systems.",
        "Sources   /   Cycle 1 numerical scores   •   Cycle 2 scores and local scores   •   Cycle 3 balance scores.   SP uses the project standards.",
    )
    for i, (n, d) in enumerate(
        [
            ("245 / 391", "errors below 10 K"),
            ("8 / 34", "systems fully passing"),
            ("10", "errors above 40 K"),
            ("1 / 15", "inside reported widths"),
        ]
    ):
        t(0.065 + i * 0.228, 0.732, n, 20, G if i < 2 else C, weight="bold")
        t(0.065 + i * 0.228, 0.697, d, 10, T)
    s = (
        read(PREV / "scores.csv")
        + read(PREV / "local_scores.csv")
        + dat("balance_scores")
    )
    a = ax(f, 0.254, 0.31, 0.415, 0.278, "RMS and maximum absolute error (K)", "x")
    a.axvspan(0, 10, color=P)
    a.axvline(10, color=G, lw=1)
    j = [
        ("study38", "Study 38"),
        ("replace_NK-F", "NaF–KF exchange"),
        ("replace_LC-Cl", "LiCl–CsCl exchange"),
        ("P12_bal_rep", "Conserved contacts"),
        ("T12_assign", "Thermal shell"),
        ("SP", "SP"),
    ]
    t(0.72, 0.614, "RMS", 10, T, weight="bold")
    t(0.795, 0.614, "Worst", 10, T, weight="bold")
    t(0.88, 0.614, "Pass", 10, T, weight="bold")
    for i, (k, label) in enumerate(j):
        q = next(q for q in s if q["model"] == k and q["panel"] == "full")
        u = float(q["rms_K"])
        v = float(q["peak_K"])
        a.plot([u, v], [i, i], lw=2, color=L)
        a.scatter([u, v], [i, i], s=42, color=[G, C], zorder=5)
        for x, d, c in zip(
            [0.72, 0.795, 0.88], [f"{u:.2f}", f"{v:.2f}", q["below10"]], [G, C, N]
        ):
            t(x, 0.582 - 0.04633 * (i + 0.5), d, 10, c)
    a.set(
        xlim=(0, 102), ylim=(5.5, -0.5), yticks=range(6), yticklabels=[k[1] for k in j]
    )
    a.tick_params(axis="y", pad=9)
    t(0.065, 0.220, "Why the target matters", 14, weight="bold")
    t(
        0.065,
        0.158,
        "Two LiF–CsF readings at 75 mol% CsF differ by 31.1 K. For a single equilibrium event, even a perfect\nmodel would miss at least one by 15.55 K. Allowing both reported widths still leaves a 12.8 K floor.",
        11,
        T,
        linespacing=1.5,
    )
    t(
        0.065,
        0.089,
        "The separate 29-temperature numerical panel gives Study 38 an RMS of 19.37 K and a peak of 53.37 K.",
        10,
        G,
        weight="bold",
    )
    finish(f, p)


def page2(p):
    f, t = page(
        2,
        "Chloride transfer",
        "Nine nominal passes depend on the assumptions",
        "LiCl–NaCl–KCl   /   Five DTA feeds, five first-melting estimates and four liquidus estimates from Lu et al.",
        "Sources   /   Lu et al., Tables 1–2, doi.org/10.1360/TB-2019-0416   •   Cycle 3 sensitivity, held scores and hundred.   All tests retrospective.",
    )
    a = ax(f, 0.16, 0.36, 0.405, 0.37, "Predicted minus measured (K)", "x")
    a.axvspan(-10, 10, color=P)
    a.axvline(0, lw=0.8, color=G)
    z = [r for r in dat("sensitivity") if r["name"] == "smallS"]
    b = {r["id"]: r for r in dat("hundred")}
    labels = []
    for i, q in enumerate(z):
        k = q["id"] + ("_onset" if q["event"] == "lower" else "_upper")
        labels.append(
            q["id"][-1] + "   " + ("first" if q["event"] == "lower" else "last")
        )
        a.plot([float(q["low"]), float(q["high"])], [i, i], color=G, lw=2.2)
        a.scatter(float(q["nominal"]), i, s=36, color=G, zorder=3)
        a.scatter(float(b[k]["common"]), i + 0.21, marker="D", s=21, color=C, zorder=3)
    a.set(
        xlim=(-20, 21),
        ylim=(8.65, -0.6),
        yticks=range(9),
        yticklabels=labels,
        xticks=[-20, -10, 0, 10, 20],
    )
    a.plot([], [], marker="o", color=G, label="Directional entropy")
    a.scatter([], [], color=C, marker="D", label="Study 38")
    a.legend(loc="upper left", bbox_to_anchor=(-0.10, -0.085), ncol=2, fontsize=9)
    t(0.62, 0.75, "Worst error on these nine (K)", 12, weight="bold")
    for j, (x, y) in enumerate(
        [
            ("Study 38, same crystal", 18.32),
            ("Directional entropy", 9.46),
            ("Alternate crystal", 10.82),
            ("Calibration stress", 11.46),
            ("Composition stress", 13.27),
        ]
    ):
        t(0.62, 0.692 - 0.052 * j, x, 10, T)
        t(
            0.924,
            0.692 - 0.052 * j,
            f"{y:.2f}",
            11,
            G if y < 10 else C,
            ha="right",
            weight="bold",
        )
    t(
        0.62,
        0.36,
        "Lines show six changes of 0.5 mol%\nbetween components at fixed total.\nThe shaded band marks the target.\nThe 2 K calibration test is separate.",
        10,
        T,
        linespacing=1.46,
    )
    t(
        0.065,
        0.214,
        "The 100-temperature chloride check still has seven binary failures",
        14,
        weight="bold",
    )
    t(
        0.065,
        0.123,
        "The local equation passes 93/100, with 5.72 K RMS and a 17.80 K peak. Selecting the equation again\nwhile withholding each source yields 88/100, 6.26 K RMS and the same peak. With Lu withheld, the\nremaining measurements select another equation. Its worst miss on Lu is 17.16 K.",
        10.7,
        T,
        linespacing=1.46,
    )
    finish(f, p)


def page3(p):
    f, t = page(
        3,
        "Phase identity",
        "First and final melting separate above 9% NaCl",
        "LiCl and KCl are held at 59.2 to 40.8 within the host. The common crystal has a Li–K penalty of 100 kJ/mol.",
        "Sources   /   Ding et al., Tables 2 and 4, KIT 1000152021   •   Cycle 3 sections, switches and latent heat calculations.   Equilibrium predictions.",
    )
    a = ax(f, 0.103, 0.385, 0.42, 0.345, "Temperature (K)")
    for n, c, label in [("38", C, "Study 38"), ("smallS", G, "Directional entropy")]:
        q = [r for r in dat("sections") if r["name"] == n and r["W"] == "100000"]
        a.plot(100 * col(q, "n"), col(q, "top"), color=c, lw=2, label=label)
        a.plot(100 * col(q, "n"), col(q, "onset"), color=c, lw=1.7, ls="--")
    for i, s, x, h, u, c in records():
        if i.startswith("Ding"):
            a.scatter(
                float(i[4:]),
                h,
                s=26,
                marker="o",
                facecolor="white",
                edgecolor=N,
                zorder=3,
            )
            if c[1]:
                a.scatter(float(i[4:]), c[1], s=42, marker="v", color=B)
    a.set(
        xlim=(-0.6, 20),
        ylim=(605, 742),
        xlabel="NaCl (mol%)",
        xticks=[0, 5, 9, 12.6, 15, 19],
    )
    a.legend(loc="upper left", fontsize=9)
    b = ax(f, 0.618, 0.385, 0.305, 0.345, "Isothermal melting (% of feed)")
    labs = ["5", "9", "12.6", "15", "19"]
    for i, (n, c) in enumerate([("38", C), ("smallS", G)]):
        r = [
            q
            for q in dat("latent")
            if q["name"] == n and q["W"] == "100000" and q["feed"].startswith("Ding")
        ]
        assert [q["feed"][4:] for q in r] == labs
        b.bar(
            np.arange(5) + 0.18 * (2 * i - 1), 100 * col(r, "melt"), width=0.34, color=c
        )
    b.set(ylim=(0, 100), xticks=range(5), xticklabels=labs, xlabel="NaCl (mol%)")
    t(
        0.065,
        0.288,
        "Solid lines show final melting and dashed lines show first melting. Circles mark heating onsets. Blue triangles\nmark secondary cooling peaks. Each bar shows the jump in liquid amount at the four-phase reaction.",
        10,
        T,
        linespacing=1.5,
    )
    t(0.065, 0.205, "A single peak can conceal several reactions", 14, weight="bold")
    t(
        0.065,
        0.124,
        "The local model predicts a two-crystal minimum at 616.79 K and a transition involving three crystals at\n617.12 K. At 9 mol% NaCl, only 1.65% melts isothermally at the transition, versus 21.94% for Study 38.\nNeither fraction can be read directly from an unresolved calorimeter peak.",
        10.8,
        T,
        linespacing=1.5,
    )
    finish(f, p)


def page4(p):
    f, t = page(
        4,
        "Next experiment",
        "Two measurements can separate the mechanisms",
        "The two directional models use identical binary liquids and predict similar melting temperatures. Their heat signatures differ.",
        "Predictions only   /   Cycle 3 CONTRAST.md gives feed recipes, exact differences, binary corrections and uncertainty propagation.",
    )
    a = ax(f, 0.175, 0.425, 0.345, 0.30, "Heat of mixing (kJ/mol)", "x")
    b = ax(f, 0.605, 0.425, 0.32, 0.30, "Log activity contrast", "x")
    lab = [
        ("38", "Study 38"),
        ("smallS", "Small, entropy"),
        ("smallH", "Small, energy"),
        ("full1", "Full network"),
        ("largeS", "Reverse, entropy"),
    ]
    for i, (n, title) in enumerate(lab):
        q = next(
            q
            for q in dat("calorimetry")
            if q["feed"] == "round" and q["name"] == n and q["T"] == "1120"
        )
        k = next(
            q
            for q in dat("contrast")
            if q["name"] == n and q["t"] == "1100.0" and q["relative"] == "False"
        )
        for f1, u, w in [
            (a, float(q["stocks"]) / 1000, 0.036),
            (b, float(k["C"]), 0.055),
        ]:
            c = [N, G, B, T, C][i]
            f1.scatter(u, i, color=c, s=69, zorder=4)
            f1.text(
                u + w,
                i,
                f"{u:.2f}" if abs(u) > 0.005 else "≈ 0",
                va="center",
                color=c,
                weight="bold",
                fontsize=9,
            )
    a.set(
        yticks=range(5),
        yticklabels=[q[1] for q in lab],
        ylim=(4.5, -0.5),
        xlim=(-2.28, -1.45),
        xlabel="Two molten stocks at 1120 K",
    )
    b.set(
        yticks=[],
        ylim=(4.5, -0.5),
        xlim=(-0.68, 0.82),
        xlabel="Six component ratios at 1100 K",
    )
    b.axvline(0, color=T, lw=0.7)
    t(0.065, 0.293, "1    Measure the heat of mixing", 13, G, weight="bold")
    t(
        0.065,
        0.169,
        "Combine LiCl/NaCl and NaCl/KCl melts to reach\n42/32/26 mol% LiCl/NaCl/KCl. The energy and\nentropy variants differ by 353 J/mol. They have\nidentical predicted excess heat capacities.",
        10.7,
        T,
        linespacing=1.58,
    )
    t(0.555, 0.293, "2    Measure the activity contrast", 13, G, weight="bold")
    t(
        0.555,
        0.169,
        "Compare LiCl/KCl activity ratios along 0 and\n30 mol% NaCl sections. Second differences\ncancel regular and subregular binary terms.\nComposition assays remain essential.",
        10.7,
        T,
        linespacing=1.58,
    )
    t(
        0.065,
        0.092,
        "Independent phase identification and a new source holdout remain necessary before promotion.",
        10.5,
        N,
        weight="bold",
    )
    finish(f, p)


if __name__ == "__main__":
    with PdfPages(
        OUT / "research.pdf",
        metadata={
            "CreationDate": None,
            "ModDate": None,
            "Title": "Molten salt research | Three research cycles",
        },
    ) as p:
        for fn in [page1, page2, page3, page4]:
            fn(p)
