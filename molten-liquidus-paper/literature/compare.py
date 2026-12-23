"""Reproduce published curve comparisons without changing any experimental selection."""

import csv
import math
from pathlib import Path
from bisect import bisect_right

root = Path(__file__).resolve().parent


def read(name):
    with (root / name).open() as f:
        return {r["id"]: r for r in csv.DictReader(f)}


def save(name, records):
    with (root / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)


data = read("dft_readings.csv")
decisions = read("order_decisions.csv")
assert list(data) == list(decisions)
for key, r in data.items():
    assert all(r[k] == decisions[key][k] for k in ("system", "study"))
    assert all(
        abs(float(r[k]) - float(decisions[key][k])) < 1e-9 for k in ("observed", "x")
    )
    r["ordered"] = decisions[key]["ordered"]
assert sum(r["ordered"] == "True" for r in data.values()) == 56


def linear(points, x):
    assert points[0][0] <= x <= points[-1][0]
    j = min(len(points) - 1, bisect_right([k for k, v in points], x))
    a, b = points[j - 1]
    c, d = points[j]
    return b + (x - a) * (d - b) / (c - a)


# Basin et al., p.1510, with x in mol% KCl. Use the high branch.
def basin(x):
    k = 100 * (1 - x)
    li = 100 * x
    return 273.15 + max(
        607.2 - 3.4198 * k - 0.063255 * k * k,
        773.97 - 3.4562 * li - 0.023368 * li**2 - 0.00071877 * li**3,
    )


curves = {}


def register(sys, name, points, kind):
    knots = sorted(points)
    assert len({a for a, b in knots}) == len(knots)
    curves[sys, name] = (knots, kind)


# Figure 6. The column coordinate increases toward pure CsF. Outside the
# crowded markers, individual strokes separate best on the NaF-rich side.
shared = [(267, 116.5), (292, 130), (310, 140.5), (329, 150.5)]
jrc = [
    (370, 173.5),
    (428, 205),
    (460, 221.5),
    (520, 253),
    (580, 288),
    (650, 328),
    (735, 376.5),
    (790, 408.5),
    (850, 445),
    (915, 485),
    (950, 507.5),
    (1005, 543.5),
    (1050, 574),
    (1100, 609),
    (1130, 631),
    (1185, 672),
    (1230, 707),
    (1268, 737.5),
    (1320, 782),
    (1355, 812),
    (1380, 835.5),
    (1420, 873.5),
    (1430, 883.5),
    (1488, 942.5),
    (1504, 959.5),
    (1544, 1003.5),
    (1551, 1012.5),
    (1564, 1028),
    (1600, 1067),
    (1623, 1098),
    (1695, 1063.5),
    (1720, 1051),
]
lip = [
    (370, 168.5),
    (428, 195.5),
    (460, 210),
    (520, 237),
    (580, 264),
    (650, 296),
    (735, 336),
    (770, 353.5),
    (800, 368.5),
    (850, 394.5),
    (915, 430.5),
    (950, 451),
    (1005, 484.5),
    (1050, 513.5),
    (1100, 547.5),
    (1130, 569),
    (1185, 610),
    (1230, 646),
    (1268, 678),
    (1320, 724.5),
    (1355, 758.5),
    (1380, 781.5),
    (1420, 822.5),
    (1448, 852.5),
    (1488, 897),
    (1504, 915.5),
    (1528, 945),
    (1564, 991),
    (1572, 1001.5),
    (1600, 1039),
    (1628, 1077.5),
    (1638, 1096),
    (1695, 1068.5),
    (1720, 1056),
]
# In the unresolved widths of overlapping strokes use shared band centers.
right = [
    (1765, 1031.5),
    (1790, 1020),
    (1810, 1008.5),
    (1850, 991.5),
    (1900, 966.5),
    (1980, 930),
    (2000, 920),
    (2048, 897),
    (2060, 891),
]
for label, region in [
    ("JRCMSD as plotted in Lipkina 2022", jrc),
    ("Lipkina 2022", lip),
]:
    register(
        "NC-F",
        label,
        [
            ((2101.5 - u) / 1865, 1300 - (v - 19.5) * 500 / 1302)
            for u, v in shared + region + right
        ],
        "trace",
    )
# Davydov and Tkachev. Upper solid lines. Scale 2 K per vertical pixel.
for sys, fig, top, points in [
    (
        "LK-F",
        2,
        1200,
        [
            (56, 30.8),
            (65, 40),
            (90, 63.5),
            (120, 92.5),
            (145, 118.5),
            (165, 140),
            (185, 162.5),
            (193, 172),
            (199, 179),
            (204.256, 183.45),
            (211, 175.5),
            (218, 167),
            (225, 158.5),
            (250, 131.5),
            (270, 111.5),
            (290, 94),
            (310, 77.5),
            (330, 61.5),
            (350, 45.5),
            (365, 34.5),
            (375, 26.5),
            (384, 18.85),
        ],
    ),
    (
        "NC-F",
        4,
        1320,
        [
            (56, 148.15),
            (65, 154.5),
            (75, 160.5),
            (86, 166.5),
            (95, 172),
            (100, 175),
            (105.528, 176.9),
            (111, 172.5),
            (122, 164.5),
            (130, 158.5),
            (150, 143.5),
            (175, 126.5),
            (200, 110.5),
            (225, 96),
            (250, 82),
            (275, 69),
            (300, 56.5),
            (325, 44.5),
            (345, 35.5),
            (360, 28.5),
            (375, 21.5),
            (384, 17.1),
        ],
    ),
]:
    register(
        sys,
        "Davydov and Tkachev 2021",
        [
            (1 - (u - 56) / 328 if fig == 2 else (u - 56) / 328, top - 2 * (v - 10))
            for u, v in points
        ],
        "trace",
    )
# Davydov and Elterman. The authors give discrete points at 10 mol% steps
# plus a labeled eutectic. Preserve the published endpoints and eutectic.
for sys, eos, left, right, xe, te, yp in [
    (
        "NC-F",
        False,
        1044,
        1306,
        0.151,
        986,
        [513.5, 505.5, 449.5, 399.5, 353.5, 312, 273.5, 236.5, 200.5],
    ),
    (
        "NC-F",
        True,
        951,
        1175,
        0.287,
        828,
        [619.5, 668.5, 713.5, 682.5, 646.5, 607, 557.5, 498.5, 419.5],
    ),
    (
        "NC-Cl",
        False,
        965,
        1120,
        0.321,
        849,
        [468.5, 523.5, 584, 538, 467.5, 400.5, 340, 282.5, 230.5],
    ),
    (
        "NC-Cl",
        True,
        898,
        1080,
        0.423,
        805,
        [553.5, 585.5, 619.5, 657, 624.5, 565.5, 499.5, 425.5, 340.5],
    ),
]:
    span = 800 if sys == "NC-F" else 600
    knots = [(0, left), (1, right), (xe, te)] + [
        (j / 10, 600 + (982 - y) * span / 924) for j, y in enumerate(yp, 1)
    ]
    register(
        sys,
        "Davydov and Elterman 2024 " + ("with EoS" if eos else "without EoS"),
        knots,
        "markers",
    )

save(
    "knots.csv",
    [
        dict(system=sys, model=model, method=kind, x=x, T_K=t)
        for (sys, model), (points, kind) in curves.items()
        for x, t in points
    ],
)
scores = []
obs = []
for panel, flag in [
    ("ordered", "ordered"),
    ("full A", "included_in_article"),
    ("full B", "included_with_SP_diagram"),
]:
    for sys in ["LK-Cl", "LK-F", "NC-Cl", "NC-F", "NR-F"]:
        subset = [r for r in data.values() if r[flag] == "True" and r["system"] == sys]
        models = {
            "DFT-informed": "candidate",
            "SP": "SP",
            "FTsalt": "FTsalt",
            subset[0]["diagram"]: "local",
        }
        if sys == "LK-Cl":
            models["Basin 2008"] = "polynomial"
        models.update(
            {name: kind for (key, name), (p, kind) in curves.items() if key == sys}
        )
        for model, kind in models.items():
            group = []
            for r in subset:
                x = float(r["x"])
                T = float(r["observed"])
                if kind == "polynomial":
                    pred = basin(x)
                elif kind in ["trace", "markers"]:
                    pred = linear(curves[sys, model][0], x)
                else:
                    pred = float(r[kind])
                group.append(
                    dict(
                        panel=panel,
                        system=sys,
                        model=model,
                        id=r["id"],
                        study=r["study"],
                        x=x,
                        T_K=T,
                        calculated_K=pred,
                        error_K=pred - T,
                    )
                )
            obs.extend(group)
            worst = max(group, key=lambda r: abs(r["error_K"]))
            scores.append(
                dict(
                    panel=panel,
                    system=sys,
                    model=model,
                    N=len(group),
                    RMSE_K=math.sqrt(
                        sum(v["error_K"] ** 2 for v in group) / len(group)
                    ),
                    worst_K=abs(worst["error_K"]),
                    worst_id=worst["id"],
                    below10=sum(abs(v["error_K"]) < 10 for v in group),
                )
            )
save("temperatures.csv", obs)
save("comparison.csv", scores)
