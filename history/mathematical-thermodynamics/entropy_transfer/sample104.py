"""Two mutually exclusive composition scenarios for the same ORNL mass readings."""

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from base28 import save, metrics, SCORE, R
from rb_cycle import (
    X,
    FUS,
    MAXT,
    MINT,
    ANCHOR,
    mixture,
    cp,
    anchors,
    KAYLOR,
    vector,
    PER,
)
from assembly import Mix, MASS, MONO, METHODS
from competition import Crust, highest
from phase_reference import fusion

LOW = 678.9
K = 0.114
NOM = np.array([0.43, 0.0, 0.57])
ALT = np.array([0.43, 0.114, 0.456])
M = MASS[[0, 2, 3]]


def reverse():
    m = NOM @ M
    for source, a, b, da, db in [
        ("fusion", 1800.0, 55.0, 5.0, 0.5),
        ("capacity", 9.29, 0.284, 0.005, 0.0005),
    ]:

        def k(mm):
            return (m - mm) / (M[2] - M[1])

        lo = 2 * (a - da) / (b + db)
        hi = 2 * (a + da) / (b - db)
        q = 2 * a / b
        yield [
            source,
            a,
            b,
            q,
            lo,
            hi,
            k(q),
            k(hi),
            k(lo),
            m,
            b * m / 2,
            ALT @ M,
            b * (ALT @ M) / 2,
        ]


def pure_delta(x):
    h = next(v for kind, t, v in anchors() if kind == "tabulated" and t == LOW)
    assert x[0] == X
    kr = CubicHermiteSpline([600, 700], [15640, 21147], [54.266, 55.856])
    k = 74074 + 71.965 * (ANCHOR - 1131) - kr(LOW)
    r = 4.184 * (np.interp(ANCHOR, *KAYLOR.T) - 5198)
    return h + x[1] * (k - r)


def solid_heat(x, t, key):
    # At 678.9 K below the estimated terminal liquidus.
    # Products of reaction produce 2m moles of compound for m moles of consumed Li.
    # Residual K and Rb form a homogeneous solid solution.
    a, k, b = x
    g, h, _ = vector(key, t)
    d = min(a, b)
    if key == "zero":
        d = 0.0

    def phase(m):
        n = b - m + k
        z = 2500 * k * (b - m) / n if n else 0.0
        mix = (
            z
            if not k or b == m
            else z + R * t * (k * np.log(k / n) + (b - m) * np.log((b - m) / n))
        )
        return mix + 2 * m * g, z + 2 * m * h

    yield "separate", 0.0, 0.0, 0.0
    if k or d > 0:
        yield "without_AB", 0.0, *phase(0.0)
    if d:
        yield "full", d, *phase(d)

        def f(z):
            y = k / (b - z + k)
            return 2 * g - (R * t * np.log1p(-y) + 2500 * y * y)

        if f(0.0) >= 0:
            z = 0.0
        elif f(d) <= 0:
            z = d
        else:
            from scipy.optimize import brentq

            z = brentq(f, 0, d)
        yield "stable", z, *phase(z)


def examples():
    for law in MONO:
        yield "printed", Mix("LR", law), NOM, 70.7
        for method in METHODS:
            yield "KF_case", Mix("LKR", law, method), ALT, ALT @ M
    yield "printed", Mix("LR", size="classic"), NOM, 70.7
    for method in METHODS:
        yield "KF_case", Mix("LKR", method=method, size="classic"), ALT, ALT @ M


def main():
    save(
        "mass_inferred",
        "source per_atom per_g implied low high replace replace_min replace_max binary binary_per_atom ternary ternary_per_atom",
        reverse(),
    )
    t = np.linspace(MINT, MAXT, 382)
    stats = []
    series = []
    corrections = []
    fraction = []
    for tag, m, x, mass in examples():
        xx = x if len(m.sys) == 3 else x[[0, 2]]
        basis = m.build(xx)
        f = mass / 70.7
        ref = cp(t) * f
        ph = xx @ m.cp("SP")
        g, h, c = basis.bulk(t)
        pred = ph + c
        dh = (t - MINT) * ph + h - h[0]
        error = pred - ref
        scale = error / (0.1 * ref)
        diff = dh - f * (mixture(t) - mixture(MINT))
        at = Crust(m)
        tl, i, _, latent = highest(at.prepare(xx), scan=True)
        hhi = basis.bulk(ANCHOR)[1]
        hbase = pure_delta(x)
        measured = f * (mixture(ANCHOR) - mixture(LOW, True))
        melt = xx @ np.array([fusion(i, FUS)[1] for i in m.ids]) + basis.bulk(FUS)[1]
        label = "classic" if m.size == "classic" else m.law
        prefix = [tag, label, m.method, m.count, mass]
        stats.append(
            prefix
            + [
                tl,
                at.phases[i],
                tl - FUS,
                latent,
                *metrics(error),
                *metrics(scale)[::4],
                pred[0],
                pred[-1],
                ref[0],
                ref[-1],
                diff[-1],
                max(abs(diff)),
                hhi,
                hbase,
                measured,
                measured - hbase - hhi,
            ]
        )
        for a, v, b, w, d in zip(t, pred, ref, scale, diff, strict=True):
            series.append(prefix + [a, b, v, v - b, w, d])
        for key in ["zero", "SP", "MP25", "PS", "JARVIS"]:
            for case, n, gs, hs in solid_heat(x, LOW, key):
                if (
                    case == "separate"
                    and key != "zero"
                    or case == "without_AB"
                    and key != "zero"
                ):
                    continue
                corrections.append(
                    prefix
                    + [
                        key,
                        case,
                        n,
                        gs,
                        hs,
                        hbase,
                        hhi,
                        measured,
                        hbase + hhi - hs,
                        measured - hbase - hhi + hs,
                        f * (mixture(MAXT) - mixture(MINT)) * 0.10,
                    ]
                )
            for case, n, gs, hs in solid_heat(x, FUS, key):
                if (
                    case == "separate"
                    and key != "zero"
                    or case == "without_AB"
                    and key != "zero"
                ):
                    continue
                fraction.append(
                    prefix
                    + [
                        key,
                        case,
                        n,
                        hs,
                        melt - hs,
                        55 * PER * f,
                        melt - hs - 55 * PER * f,
                    ]
                )
    key = "sample law method count mass "
    save(
        "mass_heat",
        key
        + "liquidus phase residual latent "
        + SCORE
        + " rms_z peak_z start end OR_start OR_end rise_error max_rise_error Hmix pure rise gap_without",
        stats,
    )
    save("mass_temperature", key + "T observed pred err z increment_err", series)
    save(
        "mass_cycle",
        key + "solid case extent Gsolid Hsolid pure Hmix measured pred gap liq10",
        corrections,
    )
    save("mass_fusion", key + "solid case extent Hsolid pred formal55 gap", fraction)


if __name__ == "__main__":
    main()
