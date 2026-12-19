"""Test composition-resolved heavy-salt enthalpy and phase markers.

A solid compound can preempt a liquidus branch. Compare only exterior markers
assigned to an endmember. Report the compound driving force at each root.
"""

import numpy as np
from scipy.optimize import brentq
from base import R, p, HERE, save
from contact import amplitude, weight, shape
from alkali import response, Z, SALT
import csv


def points(j):
    with (HERE / "inputs" / "heavy_phase.csv").open() as f:
        for r in csv.DictReader(f):
            if int(r["j"]) != j:
                continue
            a, b = float(r["col"]), float(r["row"])
            if j == 3:
                q = (a - 157.5 - 4 * (b - 68) / 798) / (1181.5)
                x = 1 - q
                l = np.array([866, 707, 547, 389, 228, 68.5])
                y = np.array([863, 705, 546, 386, 226, 67])
                tick = [400, 500, 600, 700, 800, 900]
                u = q
            else:
                x = (a - 106 - 4.5 * (b - 52) / 933) / 1389.5
                l = np.array([985, 801.5, 615.5, 428, 243, 53])
                y = np.array([977.5, 794.5, 607, 423, 236, 47.5])
                tick = [400, 500, 600, 700, 800, 900]
                u = x
            t = np.interp(-b, -((1 - u) * l + u * y), tick) + 273.15
            yield r["reference"], x, t


def hf(j, t):
    return np.array(
        [
            p.f.fusion(t)[0],
            2388 + 251.453 * t + 0.019268 * t * t - 39.367 * t * np.log(t) + 251000 / t
            if j == 3
            else 3451 + 176.219 * t + 0.008872 * t * t - 27.372 * t * np.log(t),
        ]
    )


def prior(j, x, t):
    """Eqs. 26, 27 and 29 in Sangster and Pelton. x is LiF."""
    if j == 3:
        h = -17155.0 - 6275 * x
        s = -22.166 + 49.002 * (1 - x) - 33.980 * (1 - x) ** 2
        b = h - t * s
        d = -6275.0 - t * (-49.002 + 67.96 * (1 - x))
        dd = 67.96 * t
    else:
        h = b = -11050.0 - 7450 * x - 5525 * x * (1 - x)
        d = -7450.0 - 5525 * (1 - 2 * x)
        dd = 11050.0
    v = x * (1 - x)
    return np.array(
        [v * b, v * h, 0.0, v * d + (1.0 - 2 * x) * b, v * dd + 2 * (1 - 2 * x) * d - 2 * b]
    )


def drive(fn, j, x, t):
    g, h, c, d, dd = fn(x, t)
    mu = g + np.array([1 - x, -x]) * d + R * t * np.log([x, 1 - x])
    # Retain the prior inferred solid formation energy when replacing the liquid.
    fusion = 13700.0 - 18.316 * t if j == 3 else 17950.0 - 23.400 * t
    stoich = prior(j, 0.5, t)[0] - R * t * np.log(2.0)
    return np.r_[mu + hf(j, t), fusion + 0.5 * sum(mu) - stoich]


def transfer(f, j, ratio, mode="static"):
    # Independent of exterior phase points, conditional on g at one low T,
    # and h at one high T at each composition.
    a = weight(Z[0], Z[j], 0.5)
    tb, th = (743.15, 1171.15) if j == 3 else (767.15, 1024.15)
    b0 = f(tb)[0]
    h0 = f(th)[1]

    def corrected(x, t):
        g, h, c = f(t)
        part = g - h0 - (b0 - h0) * t / tb
        v, d, dd = shape(a, x)
        corr = ratio * np.array([v * part, v * (h - h0), v * c, d * part, dd * part])
        if mode == "static":
            return prior(j, x, t) + corr
        # Alternative with only the equimolar anchors retained.
        return (
            prior(j, 0.5, t)[0] * np.array([v, 0.0, 0.0, d, dd])
            + np.array([0, v * prior(j, 0.5, t)[1], 0, 0, 0])
            + corr
        )

    return corrected


def probe(j, fn):
    rows = []
    for ref, x, t in points(j):
        branch = int(x < 0.5)
        if j == 3:
            branch = int(x < 0.47)
        pred = brentq(lambda u: drive(fn, j, x, u)[branch], 620, 1330)
        v = drive(fn, j, x, pred)
        rows.append([ref, x, t, pred, pred - t, *v])
    return rows


def run():
    scores = []
    data = []
    for j in [3, 4]:

        def record(n, label, mode, fn):
            rows = probe(j, fn)
            data.extend([SALT[j], n, label, mode, *r] for r in rows)
            v = np.array([r[1:] for r in rows])
            x = v[:, 0]
            err = v[:, 3]
            scores.append(
                [
                    SALT[j],
                    n,
                    label,
                    mode,
                    *p.metrics(err),
                    *p.metrics(err[x > 0.5]),
                    *p.metrics(err[x < 0.5]),
                    max(v[:, 4:].max(axis=1)),
                    int(sum(v[:, 4:].max(axis=1) > 0.01)),
                    fn(0.5, 1360.0)[1],
                    fn(0.5, 760.0)[1],
                    fn(0.5, 1176.0)[0],
                ]
            )

        record("old", "old", "static", lambda x, t: prior(j, x, t))
        record("old", "zero", "equimolar", transfer(amplitude("inverse"), j, 0.0, "equimolar"))
        for n in ["inverse", "tree8", "mean", "star8"]:
            f = amplitude(n)
            for rule, sc in response():
                if rule not in ["radius", "volume", "dipole", "screen", "induction", "common"]:
                    continue
                for mode in ["static", "equimolar"]:
                    record(n, rule, mode, transfer(f, j, sc[j], mode))
    save(
        "heavy_scores",
        "partner name rule anchors rms max li_rms li_max other_rms other_max max_drive preempted H1360 H760 G1176",
        scores,
    )
    save(
        "heavy_markers",
        "partner name rule anchors ref xLi T endmember_T difference Li_drive other_drive compound_drive",
        data,
    )
    for row in scores:
        if row[1] == "old" or row[1] == "tree8" and row[2] == "induction":
            print(*row[:4], np.round(row[4:], 2))


if __name__ == "__main__":
    run()
