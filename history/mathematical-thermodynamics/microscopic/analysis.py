"""Paired historical reference tests, shape sensitivity and finite connectivity."""

import numpy as np
from itertools import product
from scipy.optimize import brentq
from base import R, H0, TE, OUT, COLD, DS, CP, SE, save, contrast, A, T, BASE
from network import solve, spin
from contact import NAMES, calibrate, Kernel, center, amplitude, weight
from binary import score, ref_model, SCORES, Hdata
from transfer import response, na_amplitude, nak
from heavy import transfer
from alkali import response as scalings, SALT


def graphs():
    data = []
    for n, m, z in product([0, 1, 2], [1, 2], [1, 2, 3, 4, 6, 8, 12, 24, 60, 0]):
        vals = solve(z, "V51", n, m)
        if not vals:
            data.append([z, n, m, 0, *[np.nan] * 9])
        for o in vals:
            f = center(o)
            ent = lambda t: f(t)[1]
            g = (ent(1083) - ent(884)) / 199
            ts = np.linspace(TE, 1360, 101)
            gap = min(spin(z, o.field, o.J, t)[-1] for t in ts)
            direct = BASE + A @ np.array([ent(t) for t in T])
            data.append(
                [
                    z,
                    n,
                    m,
                    len(vals),
                    H0 - o.offset,
                    o.field,
                    o.J,
                    gap,
                    direct,
                    g,
                    contrast(ent),
                    *score(Kernel(f, calibrate()))[5:7],
                ]
            )
    save(
        "graphs", "z n m count static h J min_gap direct pooled contrast phase_rms phase_max", data
    )


def compare():
    before = []
    metrics = []
    fields = "phase_rms phase_max H1121_rms H1121_max direct pooled contrast free_T free_H anchored_H ANL_free ANL_fixed db_free_rms db_free_max db_fixed_rms db_fixed_max min_cp max_cp peak_T".split()
    data = np.genfromtxt(
        OUT / "stress.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    for r in data[data["name"] == "inverse"]:
        f = ref_model("inverse", r["shift"], r["hot"])
        before.append([r["i"], r["j"], *score(f)])
    save("previous", "i j " + SCORES, before)
    prior = np.genfromtxt(OUT / "previous.csv", delimiter=",", names=True)
    totals = []
    for name in NAMES:
        rows = data[data["name"] == name]
        ok = rows["roots"] == 1
        v = rows[ok]
        ref = prior[ok]
        assert np.all(v["i"] == ref["i"]) and np.all(v["j"] == ref["j"])
        main = (v["i"] == 10) & (v["j"] == 10)
        for field in fields:
            val = v[field]
            metrics.append([name, field, *val[main], min(val), np.median(val), max(val)])
        b1, b2, b3, b4 = (v[k] < ref[k] for k in fields[:4])
        d = abs(v["direct"] - CP) <= SE
        c = abs(v["pooled"] - COLD) <= DS
        counts = [
            d,
            c,
            d & c,
            b1,
            b2,
            b1 & b2,
            b3,
            b4,
            b3 & b4,
            b1 & b2 & b3 & b4,
            d & c & b1 & b2 & b3 & b4,
            abs(v["ANL_free"] - 749.05) <= 2.1,
            abs(v["ANL_fixed"] - 749.05) <= 2.1,
            v["turns"] > 1,
            (v["H1121_in"] >= 8),
        ]
        totals.append([name, len(ok), len(v), *[int(sum(q)) for q in counts]])
        print(totals[-1])
    save("ranges", "name field center low median high", metrics)
    save(
        "paired",
        "name attempted matched direct pooled both phase_rms phase_max phase_pair H_rms H_max H_pair all_four and_both ANL_free ANL_fixed extra_turns H8",
        totals,
    )


def sensitivity():
    a = calibrate()
    lo = min(calibrate(drop=(t, i)) for t in (1176, 1360) for i in range(len(Hdata(t)[0])))
    hi = max(calibrate(drop=(t, i)) for t in (1176, 1360) for i in range(len(Hdata(t)[0])))
    alternatives = [("fit", a), ("LOOlow", lo), ("LOOhigh", hi), ("RMS", weight(3, 4.1, 0.5))]
    for t in [1176, 1360]:
        alternatives.append((str(t), calibrate(temps=(t,))))
    out = []
    for n in ["tree8", "inverse", "mean"]:
        f = amplitude(n)
        for label, b in alternatives:
            out.append([n, label, b, *score(Kernel(f, b))])
    save("sensitivity", "name method a " + SCORES, out)
    # Gaussian log determinant. A common local coordinate in three dimensions,
    # with equimolar mean stiffness and pure spring width proxies, at fixed P.
    rows = []
    for mode in ("LiK", "LiNa"):
        kl = 818.15 / 0.17**2 if mode == "LiK" else 963.15 / 0.21**2
        a = np.array([kl, 963.15 / 0.27**2, 818.15 / 0.29**2])
        i, j = np.triu_indices(3, 1)
        entropy = 1.5 * R * np.log((a[i] + a[j]) / (2 * np.sqrt(a[i] * a[j])))
        w = response()[1]
        delta = entropy[2] - w @ entropy[:2]
        for n in NAMES:
            t = 992.15
            g = np.array([na_amplitude(t)[0], amplitude(n)(t)[0], nak(t)[0]])
            rows.append([mode, n, *entropy, delta, (g[2] - w @ g[:2]) / t, w @ g[:2] + delta * t])
    save("harmonic", "Li_source model LiNa LiK NaK projected required corrected_G", rows)
    rows = []
    ratio = dict(scalings())["induction"]
    for n in NAMES:
        f = amplitude(n)
        for j in [3, 4]:
            g = transfer(f, j, ratio[j], "equimolar")
            cross = (
                np.nan if g(0.5, 1360.0)[1] < 0.0 else brentq(lambda t: g(0.5, t)[1], 900.0, 1360.0)
            )
            rows.append(
                [
                    n,
                    SALT[j],
                    cross,
                    *[g(0.5, t)[1] for t in [935.0, 1024.15, 1171.15, 1182.0, 1286.0, 1360.0]],
                ]
            )
    save("crossing", "name partner zero_T H935 H1024 H1171 H1182 H1286 H1360", rows)


if __name__ == "__main__":
    graphs()
    compare()
    sensitivity()
