"""Beyond specific spectra. Compare uniform inverse-temperature averages by convexity."""

import numpy as np
from base import TE, E, save, OUT, BASE, CP, SE, REF, HOT, H0, D1, D2, COLD, DS, T
from contact import calibrate, power
from ternary import Mixture
from raw_bound import WT

MEAS = 18180.0
ERR = 630.0


def stats():
    # Section 5, Table S2. J/g. Three samples at four distinct rates.
    data = np.array([440.5, 438.5, 439.2, 438.8, 448.8, 445.0, 436.1, 435.3])
    delta = np.array([17.6, 17.5, 17.6, 17.6, 18.0, 17.8, 17.4, 17.4])
    b = np.sqrt(np.mean(delta**2))
    u = 2.3646 * np.std(data, ddof=1) / np.sqrt(len(data))
    save(
        "fusion_repeat",
        "n mean rms_B type_A combined printed_U nominal_M converted printed_mean printed_scale",
        [
            [
                len(data),
                np.mean(data),
                b,
                u,
                np.hypot(b, u),
                15.2,
                41.291,
                np.mean(data) * 41.291,
                MEAS,
                ERR,
            ]
        ],
    )
    return np.hypot(b, u) * 41.291


a, b, d = 1 / np.array([1360.0, 1176.0, TE])


def operator(key):
    if key == "pooled":
        start, end = np.array([1 / 1083]), np.array([1 / 884])
        weight = np.array([1 / 199])
    else:
        assert key == "raw"
        start, end = 1 / T[1:], 1 / T[:-1]
        weight = WT
    norm = weight @ (end - start)
    mean = weight @ (end**2 - start**2) / (2 * norm)
    r = (d - a) / (2 * mean - a - b)
    # Measure inequality. At either tail the density of signed measure
    # is positive, and it is strictly negative throughout the middle.
    assert r > 1 and b < start.min() and end.max() < d
    assert r * min(weight) / norm > 1 / (d - b)
    return norm, mean, r, r * min(weight) / norm, 1 / (d - b)


def base(exponent, law="shared", na="flat", offset=0.0):
    m = Mixture(power(), exponent, law, na)
    w = 4 * E[0] * E[2] / (m.coef @ E)[1]
    h = m.fusion() - w * m.ampl(TE)[1] + offset
    return w, h


def ceiling(key, cold, hot=HOT, dh=0.0, geometry=None):
    norm, mean, r, *_ = operator(key)
    if geometry is None:
        geometry = base(2 * np.arctanh(calibrate()) / np.log(4.1 / 3))
    w, h = geometry
    return h + w * (H0 + dh - (d - b) * (r * cold / norm + (1 - r) * hot * 1176 * 1360))


def limit(key, target, hot=HOT, dh=0.0, geometry=None):
    z = ceiling(key, 0.0, hot, dh, geometry)
    return (z - target) / (z - ceiling(key, 1.0, hot, dh, geometry))


def run():
    alt = stats()
    print("reconstructed scale", alt)
    eta = 2 * np.arctanh(calibrate()) / np.log(4.1 / 3)
    v = base(eta)
    print("geometry", v)
    rows = []
    rates = []
    i, j = np.indices((21, 21)).reshape(2, -1)
    dh = (i - 10) / 10 * D1
    hot = HOT + ((j - 10) / 10 * D2 - dh) / 184
    for k, val, err in [("pooled", COLD, DS), ("raw", CP - BASE, SE)]:
        print(k, operator(k))
        for geom, g in [
            ("main", v),
            ("equal", base(0.0)),
            ("rms", base(0.5)),
            ("Muggianu", base(eta, "muggianu")),
            ("Na_inverse", base(eta, na="inverse")),
            ("Na_zero", base(eta, na="zero")),
        ]:
            for label, scale in [("lower", val - err), ("center", val), ("upper", val + err)]:
                upper = ceiling(k, scale, hot, dh, g)
                row = [
                    k,
                    geom,
                    label,
                    scale,
                    *g,
                    min(upper),
                    upper[220],
                    max(upper),
                    *[sum(upper >= v0) for v0 in [MEAS, REF, MEAS - ERR, MEAS - alt]],
                    limit(k, MEAS - ERR, geometry=g),
                    limit(k, MEAS, geometry=g),
                ]
                rows.append(row)
                if geom == "main":
                    print(label, np.round(row[6:], 3))
                    rates.extend([k, label, s, t, y] for s, t, y in zip(i, j, upper))
    save(
        "fusion_ceiling",
        "operator geometry value cold weight background min central max allows_meas allows_ref allows_low allows_reconstructed cold_limit_low cold_limit_mid",
        rows,
    )
    save("fusion_grid", "operator value i j maximum", rates)
    data = np.genfromtxt(
        OUT / "stress.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    ids = []
    for n in np.unique(data["name"]):
        u = data[(data["name"] == n) & (data["roots"] == 1)]
        ok = (abs(u["direct"] - CP) <= SE) & (abs(u["pooled"] - COLD) <= DS)
        z = abs(u["anchored_H"] - MEAS) <= ERR
        free = abs(u["free_H"] - MEAS) <= ERR
        c = ceiling("pooled", u["pooled"], u["hot"], u["shift"], v)
        raw = ceiling("raw", u["direct"] - BASE, u["hot"], u["shift"], v)
        if n == "inverse":
            assert max(abs(u["anchored_H"] - c)) < 1.0e-7
            assert max(abs(u["anchored_H"] - raw)) < 1.0e-7
        central = (u["i"] == 10) & (u["j"] == 10)
        ids.append(
            [
                n,
                len(u),
                sum(z),
                sum(free),
                sum(ok & z),
                sum(ok & free),
                sum(ok & z & (u["H1121_in"] >= 8)),
                *u["anchored_H"][central],
                *c[central],
                *raw[central],
                sum(u["anchored_H"] > c + 1.0e-5),
            ]
        )
    save(
        "fusion_match",
        "model count fixed free fixed_and_cp free_and_cp fixed_cp_H8 observed_fit at_pooled at_raw breaks_convex",
        ids,
    )
    for r in ids:
        print(*r[:7], np.round(r[7:], 1))


if __name__ == "__main__":
    run()
