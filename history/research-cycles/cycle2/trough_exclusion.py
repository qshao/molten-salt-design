"""Can two distinct liquids each coincide with the overall solid products?

All inequalities here are in units of RT. All decimal input to the
sufficient inequalities and all output flags use Fraction.
"""

from itertools import product
from fractions import Fraction as F
import numpy as np
from context41 import DATA, OUT, save, read, R
from insertion import solidK
from surfaces import variants

A = (F(1, 2), F(24, 100), F(26, 100))
B = (F(40, 100), F(325, 1000), F(275, 1000))
assert np.array_equal(
    np.array([A, B], float), np.array([DATA[i].x for i in [517, 523]])
)


def vertices(x, d):
    return [
        tuple(x[k] + d * ((i == k) - (j == k)) for k in range(3))
        for i in range(3)
        for j in range(3)
        if i != j
    ]


def needed(d, a, b, collective):
    # M = max |det|/Delta_L over both polygons. Holding the other
    # argument fixed gives an affine ratio with positive denominator.
    U, V = vertices(A, d), vertices(B, d)
    gap = min(p[0] - q[0] for p, q in product(U, V))
    assert gap > 0
    M = max(abs(p[1] * q[2] - p[2] * q[1]) / (p[0] - q[0]) for p, q in product(U, V))
    # q_min is the min of w(1-w) on the two K/Rb fraction intervals.
    q_min = min(p[1] * p[2] / (1 - p[0]) ** 2 for p in U + V)
    S = min(1 - p[0] for p in U)
    T = min(1 - q[0] for q in V)
    assert S <= T
    # sup ratio of solid curvature to ideal, on both w domains and between.
    # log(1.5) < .405466 using alternating series (verified below).
    k = 1 - 5000 * q_min / (F(8315, 1000) * 735)
    if collective:
        k += 4 * F(405466, 10**6) * (F(1098, 693) - 1)
    cost = max(F(0), k - a) * M**2 / (2 * q_min * S**2 * T)
    excess = 2 * a + b / 2 - cost
    return dict(
        reallocation=float(d),
        W="collective" if collective else "regular",
        ideal=float(a),
        extra=float(b),
        gap=float(gap),
        M=float(M),
        q_min=float(q_min),
        solid_cap=float(k),
        cost=float(cost),
        exclusion=int(excess > 0),
        rigorous_coefficient=float(excess),
        numerator=excess.numerator,
        denominator=excess.denominator,
        margin_Jmol=float(excess * gap**2 * F(8314, 1000) * 693) if excess > 0 else "",
    )


def diagnostics():
    cases = []
    for W in [2500, "collective"]:
        for i, j in [(517, 523), (523, 517)]:
            x, y = (np.array(DATA[k].x) for k in [i, j])
            w = x[1] / (1 - x[0])
            v = y[1] / (1 - y[0])
            for t in [693.0, 704.15, 713.65, 714.15, 724.15, 735.0]:
                g, d = solidK(w, t, W)
                Bregman = (1 - y[0]) * (solidK(v, t, W)[0] - g - d * (v - w))
                ideal = R * t * y @ np.log(y / x)
                r = dict(
                    W=W,
                    hot=i,
                    other=j,
                    T=t,
                    solid=Bregman,
                    ideal=ideal,
                    ratio=Bregman / ideal,
                )
                for name, m in variants().items():
                    if name.startswith("replace_") and name[8:] not in (
                        "LR-F",
                        "LK-F",
                        "KR-F",
                    ):
                        continue
                    r[name] = y @ (m("LKR", "F", y, t) - m("LKR", "F", x, t)) - Bregman
                cases.append(r)
    return cases


def run():
    assert sum((-1) ** (i - 1) * F(1, i * 2**i) for i in range(1, 26)) < F(
        405466, 10**6
    )
    assert F(8314, 1000) < R < F(8315, 1000)
    cert = read(OUT / "anisotropy.csv")
    bounds = []
    for name, a, b in [
        ("weak", F(1, 5), F(0)),
        ("intermediate", F(1, 2), F(0)),
        ("ideal", F(1), F(0)),
        ("study38", F(95, 100), F(5)),
        ("SP", F(8, 10), F(5)),
    ]:
        for W in [False, True]:
            for d in [
                0,
                10,
                20,
                25,
                30,
                50,
                100,
                150,
                175,
                180,
                190,
                200,
                220,
                240,
                250,
                255,
                260,
                265,
                270,
                280,
                300,
                325,
                350,
                400,
            ]:
                r = needed(F(d, 10000), a, b, W)
                if name in ("study38", "SP"):
                    tested = any(
                        int(q["passed"])
                        and q["model"] == name
                        and float(q["d"]) >= d / 10000
                        and float(q["a"]) >= float(a)
                        and float(q["b"]) >= float(b)
                        for q in cert
                    )
                    if not tested:
                        continue
                bounds.append(dict(liquid_class=name, **r))
    save(OUT / "trough_bounds.csv", bounds)
    save(OUT / "trough_diagnostics.csv", diagnostics())
    for k in sorted(set((r["liquid_class"], r["W"]) for r in bounds)):
        good = [
            r["reallocation"]
            for r in bounds
            if (r["liquid_class"], r["W"]) == k and r["exclusion"]
        ]
        print(k, max(good, default="unresolved"))


if __name__ == "__main__":
    run()
