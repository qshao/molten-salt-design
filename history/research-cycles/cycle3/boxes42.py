"""Rigorous sensitivity of the adjacent-feed bound, by convexity on boxes.

Every observed quantity is a stated scenario. An instrument scale is not
a laboratory uncertainty for the event or for a powder aliquot.
"""

from itertools import product
from fractions import Fraction as F
from mpmath import iv
import numpy as np
from context42 import OUT, save, R
from limits42 import A, B, TA, TB, terms, SOLID

iv.dps = 42
Z = F(0)
ONE = F(1)
M = [F(k) for k in ("25.938", "41.988", "151.908")]
XB = [F(k, 100) for k in (21, 40, 39)]
MB = sum(q * m for q, m in zip(XB, M))
TRIAL = [[F(str(j)) for j in y] for y in SOLID.values()]


def exact(q):
    r = F(q)
    return iv.mpf(r.numerator) / r.denominator


def up(x):
    return float(np.nextafter(float(x.b), np.inf))


def down(x):
    return float(np.nextafter(float(x.a), -np.inf))


def interval(a, b):
    return sorted({a, b})


def group(n, lo, hi):
    return [
        (u * (1 - v), v, (1 - u) * (1 - v))
        for u, v in product(interval(lo, hi), interval(*n))
    ]


def feeds(dx=0, frame=0, ratio="same", mg=0, weight=100, rounding=0):
    # Extrema for a fraction determined by a point between two frame ticks.
    n = [(F(359, 2) + eps * (F(dx) + frame)) / 443 for eps in [-1, 1]]
    lo, hi = {
        "same": (F(".35"), F(".35")),
        "inverse": (F(".35"), F(20, 57)),
        "round": (F(1) / F("2.855"), F(1) / F("2.845")),
        "wide": (F(".345"), F(".355")),
    }[ratio]
    aa = group(n, lo, hi)
    # Exact printed fractions or an alternative, rounded *composition*.
    # Alternative rounding cases do not simultaneously include balance errors.
    if F(rounding):
        assert F(mg) == 0
        bb = [
            tuple(c + F(rounding) * d for c, d in zip(XB, z))
            for z in product([-1, 0, 1], repeat=3)
            if sum(z) == 0 and any(z)
        ]
    else:
        bb = []
        # A common inverse total weight in the whole specified range is
        # covered by the largest box at minimum total mass.
        for d in product(interval(-F(mg), F(mg)), repeat=3):
            q = [b + e * MB / F(weight) / m for b, e, m in zip(XB, d, M)]
            bb.append(tuple(b / sum(q) for b in q))
    return aa, bb


def directed(aa, bb):
    # Integrated p = Σ y log(b/a). For each a,b, Δ=b−a.
    # p ≤ Σ y Δ/a. Replace 1/a by a constant center + upper abs deviation.
    # q ≤ sqrt(Σ Δ²/min x) sqrt(Σ y²/min x −1).
    # Both resulting majorants are convex in Δ. They need checking only
    # on the product of vertex lists because Δ is linear.
    minima = [min(col) for col in zip(*aa, *bb)]
    a0 = [min(col) for col in zip(*aa)]
    a1 = [max(col) for col in zip(*aa)]
    assert min(minima) > 0
    sigmas = [
        iv.sqrt(exact(sum(u * u / z for u, z in zip(y, minima)) - 1)) for y in TRIAL
    ]
    results = [[] for y in TRIAL]
    for a, b in product(aa, bb):
        d = [v - u for u, v in zip(a, b)]
        v = [dd / (l if dd >= 0 else h) for dd, l, h in zip(d, a0, a1)]
        norm = iv.sqrt(exact(sum(e * e / m for e, m in zip(d, minima))))
        for k, y in enumerate(TRIAL):
            pos = exact(sum(u * w for u, w in zip(v, y)))
            results[k].append(pos + norm * sigmas[k])
    return [max(q, key=lambda c: c.b) for q in results]


def verifybound(aa, bb, bounds):
    for a, b in product(aa, bb):
        for n, y in enumerate(SOLID.values()):
            p, q = terms(np.array(a, float), np.array(b, float), y)
            assert p + q <= up(bounds[n]) + 1.0e-12


def test(dx, frame, ratio, mg, weight, rounding, dy, delta):
    aa, bb = feeds(dx, frame, ratio, mg, weight, rounding)
    values = directed(aa, bb)
    verifybound(aa, bb, values)
    ta = F(1350) - F(700) * (F(196) - F(dy) - F(frame)) / 376
    tb = F("1037.3") - F(delta)
    assert ta + 10 < tb - 10
    result = []
    for (k, y), bound in zip(SOLID.items(), values):
        z = exact(R) * bound
        h = z / (1 / exact(ta + 10) - 1 / exact(tb - 10))  # M=2
        t1, t2 = exact(ta), exact(tb)
        row = dict(
            dx=dx,
            frame=frame,
            ratio=ratio,
            mg=mg,
            weight=weight,
            rounding=rounding,
            dy=dy,
            temp_loss=delta,
            branch=k,
            hot=float(ta + 10),
            cold=float(tb - 10),
            max_h_at_2=up(h),
            M_for_15=down(30000 / h) if h > 0 else np.inf,
        )
        for h0 in [10, 15, 20, 25]:
            # root of (tb-ta-2e)/[(ta+e)(tb-e)]=z/h0
            w = t1 + t2
            r = w * z / (2000 * h0)
            row[f"floor_at_{h0}"] = max(
                0.0, down(w / (1 + r + iv.sqrt(1 + r * r)) - t1)
            )
        result.append(row)
    return result


def run():
    assert abs(float(F(1350) - F(700) * 196 / 376) + 10 - TA) < 1.0e-10
    assert abs(float(F("1037.3")) - 10 - TB) < 1.0e-10
    a, b = feeds()
    assert (
        np.max(abs(A - np.array(a[0], float))) < 1.0e-12
        and np.max(abs(B - np.array(b[0], float))) < 1.0e-12
    )
    rows = []
    for scenario, ratio, mg, w, rounding, delta, frames in [
        ("label", "same", "0", 100, "0", 0, 0),
        ("reverse", "inverse", "0", 100, "0", 3, 0),
        ("nominal_mass", "inverse", "0.1", 100, "0", 3, 0),
        ("frame_mass", "inverse", "0.1", 100, "0", 3, 1),
        ("large_batch", "inverse", "0.1", 150, "0", 3, 1),
        ("round_ratio", "round", "0.1", 100, "0", 3, 1),
        ("wide", "wide", "0.1", 100, "0", 3, 1),
        ("round_feed", "inverse", "0", 100, "0.005", 3, 1),
        ("double_mass", "inverse", "0.2", 100, "0", 3, 1),
    ]:
        for p in range(7):
            for q in test(p, frames, ratio, mg, w, rounding, p, delta):
                rows.append(dict(case=scenario, **q))
    save(OUT / "boxes.csv", rows)
    summary = []
    for scenario in dict.fromkeys(q["case"] for q in rows):
        for p in range(7):
            qr = [q for q in rows if q["case"] == scenario and q["dx"] == p]
            summary.append(
                dict(
                    case=scenario,
                    p=p,
                    **{r["branch"]: r["max_h_at_2"] for r in qr},
                    M_15=min(q["M_for_15"] for q in qr),
                    M_15_Na=min(
                        q["M_for_15"] for q in qr if q["branch"] in ("N", "LN")
                    ),
                    floor_15=min(q["floor_at_15"] for q in qr),
                    floor_15_Na=min(
                        q["floor_at_15"] for q in qr if q["branch"] in ("N", "LN")
                    ),
                )
            )
    save(OUT / "boxes_summary.csv", summary)
    for q in summary:
        if q["case"] in ["label", "frame_mass", "round_feed"] and q["p"] <= 4:
            print(
                q["case"],
                q["p"],
                *(
                    round(q[k], 2)
                    for k in [
                        "L",
                        "N",
                        "C",
                        "LC",
                        "LN",
                        "M_15_Na",
                        "floor_15",
                        "floor_15_Na",
                    ]
                ),
            )


if __name__ == "__main__":
    run()
