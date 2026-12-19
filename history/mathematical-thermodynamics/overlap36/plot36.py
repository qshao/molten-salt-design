"""Vector plots from the main ledger and continuous phase calculations."""

from collections import defaultdict
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
from ladder35 import read
from predict36 import CATIONS
from fullbound36 import ORDER
from multi36 import section, AXES, pixels
from volume36 import phase
from enclose36 import V12
from rubidium36 import boundary

INK = "#16374D"
MUTED = "#4C6270"
GREEN = "#007568"
ORANGE = "#BA5216"
BLUE = "#3965A3"
GOLD = "#EDB03D"
LILAC = "#78568F"
GRID = "#D7E3E6"
WASH = "#E4F3EF"
SIZE = 6.57
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.labelsize": 8.4,
        "axes.titlesize": 9.4,
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": GRID,
        "axes.labelcolor": INK,
        "axes.axisbelow": True,
        "axes.linewidth": 0.7,
        "text.color": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 7.6,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "grid.color": GRID,
        "grid.linewidth": 0.55,
        "lines.linewidth": 1.5,
        "pdf.fonttype": 42,
        "legend.fontsize": 7.9,
        "legend.frameon": False,
        "legend.handlelength": 2.2,
        "legend.columnspacing": 1.5,
        "legend.handletextpad": 0.6,
    }
)


def export(fig, name):
    fig.savefig(
        "results/" + name + ".pdf",
        metadata={"Title": name, "Creator": "Study 36", "CreationDate": None},
    )
    plt.close(fig)


def label(s, a):
    return "–".join(CATIONS[k] + a for k in s)


def axstyle(q, axis="y"):
    q.grid(axis=axis)
    q.yaxis.set_major_locator(MaxNLocator(5, min_n_ticks=3))


def curve(col, title, ls="-"):
    return Line2D([], [], color=col, ls=ls, label=title)


def dots(col, title, symbol="o", hollow=False):
    return Line2D(
        [],
        [],
        ls="",
        marker=symbol,
        ms=4.5,
        color=col,
        mfc="white" if hollow else col,
        label=title,
    )


def key(fig, items, y=1.0, n=None):
    fig.legend(
        handles=items,
        ncol=n or len(items),
        loc="upper center",
        bbox_to_anchor=(0.5, y),
        borderaxespad=0.0,
    )


def rowset(rows, **kw):
    return [r for r in rows if all(r[k] == v for k, v in kw.items())]


def values(rows, k):
    return np.array([float(q[k]) for q in rows])


def first(r):
    return float(r["x"].split("/")[0])


def mainpoints():
    full = {
        r["id"]: r
        for r in read("final_points")
        if r["law"] == "V12" and r["primary"] == "1"
    }
    g = defaultdict(dict)
    for r in read("final_points"):
        if r["id"] in full:
            g[r["law"]][r["id"]] = r
    for r in read("combo_points"):
        if r["id"] in full and r["law"] not in ("C1", "V1", "V12"):
            g[r["law"]][r["id"]] = {
                **full[r["id"]],
                "predicted": r["T"],
                "error": r["error"],
                "phase": r["solid"],
                "law": r["law"],
            }
    return g


DATA = mainpoints()
GRADES = {(q["law"], q["key"]): q for q in read("grades")}
COMPARISONS = [
    ("35", MUTED, ":"),
    ("SP", BLUE, "--"),
    ("C1", LILAC, "-."),
    ("V12", GREEN, "-"),
    ("JV1", ORANGE, (0, (4, 1, 1, 1))),
]


def distribution():
    fig, (left, r) = plt.subplots(1, 2, figsize=(SIZE, 2.69), width_ratios=[1.18, 1.0])
    fig.subplots_adjust(0.073, 0.18, 0.98, 0.793, wspace=0.29)
    for q in [left, r]:
        axstyle(q)
        q.axvspan(0, 10, color=WASH, zorder=-1)
        q.axvline(10, color=GREEN, lw=0.85, alpha=0.7)
        for law, c, ls in COMPARISONS:
            v = np.sort(np.abs(values(DATA[law].values(), "error")))
            grid = np.r_[0, v, v.max() + 1, 200]
            count = 100 * np.searchsorted(v, grid, side="right") / len(v)
            q.step(grid, count, where="post", color=c, ls=ls, lw=1.5)
        q.yaxis.set_major_formatter(PercentFormatter(decimals=0))
        q.set_xlabel("Absolute error (K)")
    left.set(
        ylim=(0, 101),
        xlim=(0, 40),
        xticks=[0, 10, 20, 30, 40],
        yticks=[0, 25, 50, 75, 100],
    )
    r.set(
        ylim=(89.5, 100.5),
        xlim=(30, 180),
        xticks=[30, 60, 90, 120, 150, 180],
        yticks=[90, 95, 100],
    )
    left.set_title("Share within each tolerance", loc="left")
    r.set_title("Largest 10% of errors", loc="left")
    key(fig, [curve(c, "Study 35" if v == "35" else v, h) for v, c, h in COMPARISONS])
    export(fig, "distribution")


def conflict():
    fig, (a, b) = plt.subplots(1, 2, figsize=(SIZE, 2.66), width_ratios=[1.0, 1.18])
    fig.subplots_adjust(0.146, 0.195, 0.979, 0.836, wspace=0.40)
    a.set_title("LiF–CsF  ·  75 mol% CsF", loc="left")
    b.set_title("NaF–CsF  ·  nearby readings", loc="left")
    for j, (i, color) in enumerate([("120", BLUE), ("108", ORANGE)]):
        r = DATA["V12"][i]
        t, w = float(r["T"]), float(r["width"])
        a.plot(
            [t - 10, t + 10],
            [j, j],
            color=color,
            alpha=0.19,
            lw=17,
            solid_capstyle="butt",
        )
        a.errorbar(t, j, xerr=w, color=color, fmt="o", capsize=4, ms=5, lw=2.5)
        a.text(t, j + 0.2, f"{t:.1f} ± {w:g}", ha="center", color=color, fontsize=8)
    a.set(
        yticks=[0, 1],
        yticklabels=["Dixon", "Lipkina"],
        ylim=(-0.48, 1.55),
        xlim=(825, 890),
        xticks=[830, 850, 870, 890],
        xlabel="Temperature (K)",
    )
    a.axvline(855.75, color=INK, lw=0.9, ls="--")
    a.text(
        855.75,
        0.40,
        "855.75 K",
        ha="center",
        bbox=dict(fc="white", ec="none", pad=1),
        fontsize=7.8,
    )
    a.grid(axis="x")
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    selected = [DATA["V12"][str(i)] for i in [77, 57, 78]]
    for r, col in zip(selected, [BLUE, ORANGE, BLUE]):
        x = first(r)
        t = float(r["T"])
        b.errorbar(x, t, yerr=10, fmt="o", capsize=3, color=col, lw=1.6, ms=4.8)
    b.set(
        xlim=(0.32, 0.42),
        ylim=(925, 1068),
        xticks=[0.32, 0.35, 0.38, 0.41],
        xlabel="Mole fraction of NaF",
        yticks=[940, 980, 1020, 1060],
    )
    b.set_ylabel("Temperature (K)", labelpad=1)
    b.text(0.333, 1048, "38.25 K gap", fontsize=8.2, color=ORANGE, weight="bold")
    b.grid(axis="y")
    export(fig, "conflict")


def profiles():
    grid = defaultdict(list)
    for r in read("topology_grid"):
        if r["law"] in ("C1", "SP"):
            grid[r["s"], r["a"], r["law"]].append(float(r["T"]))
    for group, pairs in enumerate(
        (["LN", "LK", "LR", "LC", "NK"], ["NR", "NC", "KR", "KC", "RC"])
    ):
        fig, axes = plt.subplots(5, 2, figsize=(SIZE, 7.43))
        fig.subplots_adjust(0.079, 0.073, 0.975, 0.919, wspace=0.212, hspace=0.49)
        key(
            fig,
            [
                curve(GREEN, "C1, V1 and V12"),
                curve(BLUE, "SP", "--"),
                dots(INK, "Series", "o", True),
                dots(ORANGE, "Contact", "D"),
                dots(LILAC, "Kang", "^"),
            ],
            0.997,
        )
        for j, s in enumerate(pairs):
            for k, a in enumerate(("F", "Cl")):
                q = axes[j, k]
                axstyle(q)
                q.yaxis.set_major_locator(MaxNLocator(3, min_n_ticks=2))
                for law, col, ls in [("SP", BLUE, "--"), ("C1", GREEN, "-")]:
                    t = np.array(grid[s, a, law])
                    assert len(t) == 1001
                    u = np.linspace(0, 1, len(t))
                    if law == "C1":
                        q.fill_between(
                            u, t - 10, t + 10, color="#A7DCCE", alpha=0.66, lw=0
                        )
                    q.plot(u, t, ls=ls, color=col, lw=1.4)
                for r in DATA["V12"].values():
                    if r["s"] != s or r["a"] != a:
                        continue
                    mark, col, face, size = {
                        "curve": ("o", INK, "white", 3.45),
                        "anchor": ("D", ORANGE, ORANGE, 4.2),
                    }.get(r["tag"], ("^", LILAC, LILAC, 3.5))
                    q.plot(
                        first(r),
                        float(r["T"]),
                        ls="",
                        marker=mark,
                        mfc=face,
                        mec=col,
                        ms=size,
                        mew=0.8,
                        zorder=5 if mark == "D" else 4,
                    )
                v = GRADES["V12", s + a]
                q.set_title(label(s, a), loc="left", pad=3.5)
                q.text(
                    1,
                    1.055,
                    f"{v['passes']}/{v['n']}   •   {float(v['peak']):.1f} K",
                    color=INK,
                    ha="right",
                    transform=q.transAxes,
                    fontsize=8.0,
                )
                q.set(xlim=(0, 1), xticks=[0, 0.25, 0.5, 0.75, 1])
                if j != 4:
                    q.tick_params(labelbottom=False)
                else:
                    q.set_xticklabels(["0", ".25", ".50", ".75", "1"])
                q.margins(y=0.11)
        fig.text(0.52, 0.006, "Mole fraction of the first salt", ha="center")
        export(fig, "binary" + str(group + 1))


def ladder():
    fig, axes = plt.subplots(1, 2, figsize=(SIZE, 4.95), width_ratios=[1, 1])
    fig.subplots_adjust(0.158, 0.09, 0.98, 0.885, wspace=0.70)
    for q, a in zip(axes, ["F", "Cl"]):
        p = [v for (name, k), v in GRADES.items() if name == "V12" and v["a"] == a]
        p = sorted(p, key=lambda h: (len(h["s"]), float(h["peak"])))
        if a == "Cl":
            p.extend([None, None])
        q.axvspan(0, 10, color=WASH)
        q.axvline(10, ls="--", color=GREEN, lw=0.9)
        for j, v in enumerate(p):
            if not v:
                continue
            vals = [float(GRADES[name, v["key"]]["peak"]) for name in ("V12", "SP")]
            q.plot(vals, [j, j], lw=1.3, color="#ADC3CB")
            for z, col, h, m in [(1, BLUE, "white", "D"), (0, GREEN, GREEN, "o")]:
                q.plot(vals[z], j, marker=m, ms=4.6, mfc=h, mec=col)
            if j > 0 and len(v["s"]) != len(p[j - 1]["s"]):
                q.axhline(j - 0.5, color=GRID)
        q.set(
            yticks=np.arange(len(p)),
            yticklabels=[
                ""
                if v is None
                else "".join([CATIONS[c] for c in v["s"]]) + "  ·  " + str(v["n"])
                for v in p
            ],
            xlim=(0, 101),
            ylim=(len(p) - 0.45, -0.6),
            xticks=[0, 25, 50, 75, 100],
            xlabel="Largest absolute error (K)",
        )
        q.tick_params(axis="y", length=0)
        q.grid(axis="x")
        q.set_title("Fluorides" if a == "F" else "Chlorides", loc="left")
    key(
        fig,
        [
            dots(GREEN, "V12"),
            dots(BLUE, "SP", "D", True),
            curve(GREEN, "10 K target", "--"),
        ],
    )
    export(fig, "ladder")


def multicomponent():
    fig, q = plt.subplots(figsize=(SIZE, 4.69))
    fig.subplots_adjust(0.26, 0.10, 0.98, 0.91)
    tags = ["triple", "rb_other", "quad", "INL"]
    rows = [v for v in DATA["V12"].values() if v["tag"] in tags]
    rows.sort(key=lambda r: (len(r["s"]), r["a"] == "Cl", r["s"], int(r["id"])))
    q.axvspan(-10, 10, color=WASH)
    q.axvline(0, lw=0.75, color=GREEN)
    for j, row in enumerate(rows):
        vals = [float(DATA[name][row["id"]]["error"]) for name in ("C1", "SP", "V12")]
        q.plot([min(vals), max(vals)], [j, j], color=GRID, lw=1.0)
        for v, dy, col, sym in zip(
            vals, [-0.2, 0, 0.2], [MUTED, BLUE, GREEN], ["|", "D", "o"]
        ):
            q.plot(
                v,
                j + dy,
                ms=6 if sym == "|" else 4.1,
                mfc="white" if sym == "D" else col,
                marker=sym,
                mec=col,
                mew=1.2,
            )
        if j and (
            row["a"] != rows[j - 1]["a"] or len(row["s"]) != len(rows[j - 1]["s"])
        ):
            q.axhline(j - 0.5, lw=0.7, color=GRID)
    q.set(
        yticks=range(len(rows)),
        yticklabels=[label(r["s"], r["a"]) + "   ·   " + r["id"] for r in rows],
        ylim=(len(rows) - 0.35, -0.7),
        xlim=(-45, 114),
        xticks=[-40, -20, 0, 20, 40, 60, 80, 100],
        xlabel="Calculated minus reported temperature (K)",
    )
    q.grid(axis="x")
    q.tick_params(axis="y", length=0)
    key(fig, [dots(MUTED, "C1", "|"), dots(BLUE, "SP", "D", True), dots(GREEN, "V12")])
    export(fig, "multi")


def isopleth():
    fig, qs = plt.subplots(4, 2, figsize=(SIZE, 6.83))
    fig.subplots_adjust(0.082, 0.033, 0.976, 0.91, wspace=0.23, hspace=0.60)
    args = ["NaF", "NaF", "LiF", "CsF", "NaF", "NaF", "CsF", "CsF"]
    for ax, (p, conf), component in zip(qs.ravel(), AXES.items(), args):
        case = "S5" if p.startswith("6") else "printed"
        s = conf["sys"]
        selected = [
            r for r in pixels() if r[0] == p and r[2] == case and r[3] == "upper"
        ]
        data = np.array([r[4:10] for r in selected])
        maxx = min(float(conf["span"]), data[:, 0].max() + 0.05)
        minx = max(0.0, data[:, 0].min() - 0.05)
        us = np.linspace(max(0.0001, minx), min(0.9999, maxx), 200)
        comp = section(p, us, case)
        assert (comp > 0).all()
        ix = [CATIONS[k] + "F" for k in s].index(component)
        assert np.allclose(us, comp[:, ix])
        y = [phase(V12, s, "F", x)[0] for x in comp]
        ys = [boundary(s, "F", x, "SP")[0] for x in comp]
        axstyle(ax)
        ax.plot(us, ys, "--", color=BLUE, lw=1.2)
        ax.fill_between(us, np.array(y) - 10, np.array(y) + 10, color="#B5E3D7", lw=0.0)
        ax.plot(us, y, color=GREEN)
        ax.errorbar(
            data[:, 0],
            data[:, 3],
            xerr=np.abs(data[:, 1:3].T - data[:, 0]),
            yerr=np.abs(data[:, 4:6].T - data[:, 3]),
            fmt="o",
            mfc="white",
            mec=INK,
            ms=3.6,
            mew=0.85,
            ecolor=MUTED,
            elinewidth=0.8,
        )
        for r in pixels():
            if r[0] == p and r[2] == case and r[3] in ("lower", "DSC") and r[4] >= minx:
                ax.plot(
                    r[4],
                    r[7],
                    marker="^" if r[3] == "DSC" else "s",
                    color=ORANGE,
                    ms=4.2,
                )
        ax.set_xlim(minx, maxx)
        ax.set_title(p + "   " + label(s, "F"), loc="left", pad=4)
        ax.text(
            1,
            1.065,
            component + " fraction",
            transform=ax.transAxes,
            ha="right",
            fontsize=8.0,
            color=MUTED,
        )
        ax.yaxis.set_major_locator(MaxNLocator(3, min_n_ticks=2))
        ax.xaxis.set_major_locator(MaxNLocator(4, min_n_ticks=3))
        ax.margins(y=0.1)
    key(
        fig,
        [
            curve(GREEN, "V12"),
            curve(BLUE, "SP", "--"),
            dots(INK, "Upper", "o", True),
            dots(ORANGE, "Lower", "s"),
            dots(ORANGE, "DSC", "^"),
        ],
    )
    export(fig, "sections")


def heat():
    fig, (q, b) = plt.subplots(1, 2, figsize=(SIZE, 2.82), width_ratios=[0.96, 1.28])
    fig.subplots_adjust(0.08, 0.183, 0.983, 0.792, wspace=0.43)
    data = read("audit_points")
    for ax in q, b:
        axstyle(ax)
    q.set_title("LiF–KF mixing enthalpy", loc="left")
    from compatible36 import state5
    from fullbound36 import C1

    for t, col, marker in [(1121, ORANGE, "o"), (1176, GREEN, "s"), (1360, BLUE, "^")]:
        samples = [
            r
            for r in data
            if r["law"] == "C1" and r["tag"] == "heatF" and float(r["T"]) == t
        ]
        xs = np.linspace(0.001, 0.999, 200)
        q.plot(
            xs,
            [0.001 * state5(C1, "LK", "F", [x, 1 - x], t)[2] for x in xs],
            color=col,
            lw=1.25,
        )
        q.errorbar(
            [first(r) for r in samples],
            values(samples, "target") * 0.001,
            yerr=values(samples, "width") * 0.001,
            fmt=marker,
            ms=3.5,
            capsize=1.9,
            elinewidth=0.75,
            color=col,
            mfc="white",
            mew=0.8,
        )
    q.set(
        xlim=(0, 1),
        ylim=(-5.6, 0.2),
        xticks=[0, 0.25, 0.5, 0.75, 1],
        yticks=[-5, -4, -3, -2, -1, 0],
        xlabel="Mole fraction of LiF",
        ylabel="kJ / mol",
    )
    b.set_title("Heat capacity from drop slopes", loc="left")
    b.axhspan(-1, 1, color=WASH)
    b.axhline(0, color=MUTED, lw=0.7)
    for law, col, sym in [("SP", BLUE, "D"), ("C1", GREEN, "o")]:
        sel = rowset(data, law=law, tag="slope")
        z = values(sel, "normalized")
        b.plot(
            range(9),
            z,
            ls="",
            marker=sym,
            color=col,
            ms=4.0,
            mfc="white" if sym == "D" else col,
        )
    b.set(
        xticks=[1, 5, 8],
        xticklabels=["Li–K", "Li–Cs", "Li–Rb"],
        ylabel="Residual / reported width",
        xlabel="Fluoride pair",
        xlim=(-0.5, 8.5),
    )
    for x in (2.5, 7.5):
        b.axvline(x, color=GRID, lw=0.8)
    key(
        fig,
        [
            dots(col, str(t) + " K", sym, True)
            for t, col, sym in [
                (1121, ORANGE, "o"),
                (1176, GREEN, "s"),
                (1360, BLUE, "^"),
            ]
        ]
        + [dots(GREEN, "C1 and V12"), dots(BLUE, "SP", "D", True)],
    )
    export(fig, "heat")


def stability_figure():
    from volume36 import stability, Volume

    fig, (q, b) = plt.subplots(1, 2, figsize=(SIZE, 2.69))
    fig.subplots_adjust(0.105, 0.187, 0.972, 0.772, wspace=0.39)
    for ax in q, b:
        axstyle(ax)
    q.set_title("Dilute chloride mixture", loc="left")
    q.axhline(0, color=INK, lw=0.9)
    u = np.linspace(0.00005, 0.047, 181)
    for model, col, ls in [
        (V12, GREEN, "-"),
        (Volume(18, "interchange", 1, 2), ORANGE, "--"),
    ]:
        y = [
            stability(
                model, ORDER, "Cl", np.array([0.34, 0.66 - 3 * f, f, f, f]), 1500.0
            )
            for f in u
        ]
        q.plot(100 * u, y, color=col, ls=ls)
    q.set(
        xlim=(0, 4.7),
        xlabel="Each of K, Rb, Cs (mol%)",
        ylabel="Minimum curvature / ideal",
    )
    b.set_title("Site occupancy", loc="left")
    x = np.linspace(0, 0.3, 121)
    for n, col, ls in [(12, GREEN, "-"), (18, ORANGE, "--")]:
        b.plot(x * 100, 1 - np.exp(-n * x), color=col, ls=ls)
    b.set(
        xlim=(0, 30),
        xticks=[0, 10, 20, 30],
        xlabel="Minority ion (mol%)",
        ylim=(0, 1.01),
        ylabel="Probability of ≥1 occurrence",
    )
    key(
        fig,
        [
            curve(GREEN, "V12  ·  12 draws on average"),
            curve(ORANGE, "Rejected model  ·  18 draws", "--"),
        ],
    )
    export(fig, "dilute")


def sensitivity():
    fig, (q, b) = plt.subplots(1, 2, figsize=(SIZE, 2.71))
    fig.subplots_adjust(0.085, 0.19, 0.978, 0.849, wspace=0.33)
    rows = read("grades_trials")
    for a, metric, title in [
        (q, "rms", "Point RMS (K)"),
        (b, "peak", "Largest error (K)"),
    ]:
        a.set_title(title, loc="left")
        d = len(["C1", "V1", "V12", "JV1", "JV12"])
        for i, law in enumerate(["C1", "V1", "V12", "JV1", "JV12"]):
            xs = values(rowset(rows, law=law), metric)
            p = np.quantile(xs, [0.05, 0.25, 0.5, 0.75, 0.95])
            a.plot([i, i], [p[0], p[4]], lw=1.3, color=MUTED)
            a.plot([i, i], [p[1], p[3]], lw=10, color=GREEN, solid_capstyle="butt")
            a.plot(i, p[2], marker="_", ms=8, mew=1.35, color="white")
            a.plot(
                i,
                float(rowset(read("grades_groups"), law=law, group="core")[0][metric]),
                marker="D",
                color=ORANGE,
                ms=4.5,
            )
        a.set(
            xticks=np.arange(d),
            xticklabels=["C1", "V1", "V12", "JV1", "JV12"],
            xlim=(-0.55, d - 0.45),
        )
        axstyle(a)
    export(fig, "stress")


def ensemble():
    fig, (lft, rgt) = plt.subplots(1, 2, figsize=(SIZE, 2.55))
    fig.subplots_adjust(top=0.83, left=0.109, bottom=0.22, wspace=0.41, right=0.97)
    for ax in lft, rgt:
        axstyle(ax)
    rows = rowset(read("hull_solid"), Na="0.21", K="0.05", Rb="0.74", omega="2500.0")
    x = values(rows, "delta")
    for k, c, m, title in (
        ("min_drive", GREEN, "o", "Mixed solid"),
        ("pureRb", BLUE, "s", "Pure RbF"),
    ):
        lft.plot(x, values(rows, k), color=c, lw=1.35, marker=m, ms=3.6, label=title)
    lft.axhline(0, color=INK, lw=0.9)
    lft.set_ylabel("Minimum drive (J/mol)")
    lft.set_xlabel("Temperature above 894.15 K (K)")
    lft.set_title("NaF–KF–RbF   ·   ID 524", loc="left")
    lft.legend(loc="upper right", fontsize=7.3)
    lft.set_ylim(-1050, 1260)
    lft.set_yticks([-1000, -500, 0, 500, 1000])
    rows = rowset(read("draw_scores"), group="larger")
    rgt.scatter(
        values(rows[3:], "balanced"),
        values(rows[3:], "peak"),
        s=15,
        c=BLUE,
        alpha=0.45,
        edgecolors="none",
        label="90 adaptive rules",
    )
    rgt.scatter(
        values(rows[:3], "balanced"),
        values(rows[:3], "peak"),
        s=27,
        c=GREEN,
        marker="D",
    )
    for q, xy in zip(rows, [(-15, -12), (4, -2), (-6, 6)]):
        rgt.annotate(
            q["law"],
            (float(q["balanced"]), float(q["peak"])),
            xytext=xy,
            textcoords="offset points",
            color=GREEN,
            weight="bold",
            size=7.7,
        )
    rgt.set_ylim(69, 117)
    rgt.set_xlabel("Equal-system RMS (K)")
    rgt.set_ylabel("Worst error (K)")
    rgt.set_title("89 larger-mixture readings", loc="left")
    rgt.legend(loc="upper left", fontsize=7.6)
    export(fig, "ensemble")


def host_diagram():
    from host36 import point
    from multi36 import U10

    fig, ax = plt.subplots(figsize=(SIZE, 2.83))
    fig.subplots_adjust(0.11, 0.2, 0.972, 0.83)
    axstyle(ax)
    for law, col, ls in [
        ("C1", MUTED, ":"),
        ("V12", GREEN, "-"),
        ("JV12", ORANGE, "-"),
        ("JV1", BLUE, "--"),
    ]:
        switch = next(
            q for q in read("host_switch") if q["law"] == law and q["test"] == "central"
        )
        u = np.unique(np.r_[np.linspace(0, 0.10, 151), float(switch["xCs"]), U10])
        t = [point(law, c, (0.0,) * 10)[0] for c in u]
        ax.plot(u * 100, t, color=col, ls=ls, label=law)
        ax.scatter(
            float(switch["xCs"]) * 100, float(switch["T"]), c=col, s=22, zorder=5
        )
    ax.axvline(U10 * 100, color=GRID, ls="--", zorder=-1)
    ax.scatter(
        [100 * U10, 10],
        [726.05, 729.5],
        color=INK,
        s=27,
        marker="D",
        label="Endset or heating",
    )
    ax.scatter(
        [10],
        [725.5],
        edgecolor=INK,
        facecolor="white",
        marker="s",
        s=29,
        label="Cooling",
    )
    ax.set_xlabel("CsF added (mol% of final mixture)")
    ax.set_ylabel("Temperature (K)")
    ax.set_xlim(-0.15, 10.2)
    ax.set_ylim(723, 752)
    ax.text(100 * U10 + 0.18, 725.4, "10 wt% CsF", color=INK, fontsize=8)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=6, fontsize=7.3)
    export(fig, "host")


def run():
    for name in (
        distribution,
        conflict,
        ladder,
        profiles,
        multicomponent,
        isopleth,
        stability_figure,
        heat,
        sensitivity,
        ensemble,
        host_diagram,
    ):
        print(name.__name__, flush=True)
        name()


if __name__ == "__main__":
    run()
