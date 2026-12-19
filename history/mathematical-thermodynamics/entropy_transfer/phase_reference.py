"""Formation and fusion functions. Solids share the liquid reference gauge.
All absolute/relative states return rows G, H, Cp unless labeled otherwise.
"""

import numpy as np
from scipy.optimize import brentq
from base28 import IN, read, save, R
import heavy_transfer as ht
from standards import DATA

SALT = ("Li", "Na", "K", "Rb", "Cs")
DSC = (1122.6, 1269.3, 1130.7, np.nan, 976.0)
# Sangster and Pelton, A1
HIST = np.array(
    [
        [14518, 128.435, 0.008709, -21.494, -265000],
        [10847, 156.584, 0.004950, -23.978, -107000],
        [13763, 127.035, 0.007211, -20.962, 0],
        [2388, 251.453, 0.019268, -39.367, 251000],
        [3451, 176.219, 0.008872, -27.372, 0],
    ]
)
DIX = {}
for row in read("dixon_standard", IN):
    DIX.setdefault(row["phase"], []).append(
        [float(row[k] or "nan") for k in "Tlo Thi H S a b c d e".split()]
    )


def increments(t, t0, a, b, c, d, e):
    """Integrate a + b T + c/T² + d T² + e/T and its ratio to T."""
    log = np.log(t / t0)
    u = 1 / t - 1 / t0
    v = t - t0
    w = t * t - t0 * t0
    h = a * v + b * w / 2 - c * u + d * (t**3 - t0**3) / 3 + e * log
    s = a * log + b * v - c * (1 / t**2 - 1 / t0**2) / 2 + d * w / 2 - e * u
    return h, s, a + b * t + c / t**2 + d * t**2 + e / t


def absolute(phase, t):
    t = np.asarray(t, float)
    rows = DIX[phase]
    cp = None
    h, s = rows[0][2:4]
    for i, (a, b, _, _, *k) in enumerate(rows):
        start = 298.15 if i == 0 else a
        upper = t if i == len(rows) - 1 else np.minimum(b, t)
        end = upper if i == 0 else np.maximum(a, upper)
        dh, ds, c = increments(end, start, *k)
        h = h + dh
        s = s + ds
        cp = c if i == 0 else np.where(t >= a, c, cp)
    return np.stack([h - t * s, h, cp])


def fusion(i, t, ref="SP"):
    """Liquid minus solid. Other cations fall back to SP for a missing reference."""
    t = np.asarray(t, float)
    if ref == "D" and i != 3:
        return absolute(SALT[i] + "_l", t) - absolute(SALT[i] + "_s", t)
    if ref in DATA and i in (0, 4):
        h, s, a, b, d, c = DATA[ref][i == 4]
        dh, ds, cp = increments(t, 298.15, a, b, c, d, 0.0)
        return np.stack([h + dh - t * (s + ds), h + dh, cp])
    if ref not in ("SP", "D", *DATA):
        raise ValueError(ref)
    a, b, c, e, f = HIST[i]
    return np.stack(
        [
            a + t * (b + t * c + e * np.log(t)) + f / t,
            a - c * t * t - e * t + 2 * f / t,
            -2 * c * t - e - 2 * f / t**2,
        ]
    )


def split(t):
    return (absolute("b", t) - absolute("a", t)) / 2


def compound_d(t, kind="min"):
    """(Pure liquids − CsLiF₂) per mole of component salts, Table 1."""
    p = (absolute("Li_l", t) + absolute("Cs_l", t)) / 2
    a = p - absolute("a", t) / 2
    b = p - absolute("b", t) / 2
    if kind == "min":
        return np.where(a[0] >= b[0], a, b)
    if kind not in ("a", "b"):
        raise ValueError(kind)
    return a if kind == "a" else b


def compound_sp(j, t):
    """Pure-liquid basis, per mole of component salts. Recover the SP drive exactly."""
    t = np.asarray(t, float)
    g, h = ht.prior(j, 0.5 + 0 * t, t)[:2]
    d = ht.fusion(j, t)[2]
    return np.stack(
        [d - g + R * t * np.log(2.0), (13700 if j == 3 else 17950) - h, 0 * t]
    )


def main():
    pure = []
    for i in range(5):
        for ref in ("SP", "D", *DATA):
            if (ref != "SP" and i == 3) or (ref in DATA and i not in (0, 4)):
                continue
            T = brentq(lambda t: fusion(i, t, ref)[0], 700, 1550)
            _, h, c = fusion(i, T, ref)
            pure.append(
                [
                    SALT[i],
                    ref,
                    T,
                    DSC[i],
                    T - DSC[i],
                    h,
                    c,
                    *[fusion(i, t, ref)[0] for t in (750, 900, 1050)],
                ]
            )
    save("pure", "salt ref Tm S1 delta Hm deltaCp G750 G900 G1050", pure)
    transitions = []
    tt = np.arange(500, 1401)
    q = split(tt)[0]
    for t in tt[:-1][q[:-1] * q[1:] <= 0]:
        x = brentq(lambda r: split(r)[0], t, t + 1)
        transitions.append([x, *split(x)])
    save("allotrope", "T Gba Hba Cba", transitions)
    rows = []
    for t in (
        600,
        650,
        700,
        740,
        750,
        752,
        760,
        767,
        770,
        800,
        900,
        1000,
        1100,
        1200,
        1360,
    ):
        ai = compound_d(t)
        sp = compound_sp(4, t)
        rows.append([t, *split(t), *ai, *sp, ai[0] - sp[0], ai[1] - sp[1]])
    save("compound", "T Gba Hba Cba D_G D_H D_C SP_G SP_H SP_C dG dH", rows)


if __name__ == "__main__":
    main()
