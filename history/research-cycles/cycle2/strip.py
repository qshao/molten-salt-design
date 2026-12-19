"""Two upper crossings plus one dry-state test bound the curvature budget.

Use a fixed direction between points A (517) and B (523). Probe two
solid assemblages outside that segment and a hypothetical liquid inside.
"""

from context41 import OUT, save
from interval41 import (
    I,
    RR,
    fmt,
    val,
    lit,
    mix_plane,
    excess_drive,
    fusion,
    g_and_tangent,
)
from itertools import product

A = [I(n) / 1000 for n in [500, 240, 260]]
B = [I(n) / 1000 for n in [400, 325, 275]]


def along(v):
    return [q + v * (p - q) for p, q in zip(A, B)]


def support(y, t, W):
    w = y[1] / (1 - y[0])
    assert w > 0 and w < 1
    g = mix_plane(y, y, t, W)
    r = mix_plane(y, [I(0), I(0), I(1)], t, W)
    k = mix_plane(y, [I(0), I(1), I(0)], t, W)
    assert abs(g - r * y[2] - k * y[1]) < lit("1e-25")
    d = fusion("L", t) + fusion("R", t) - 2 * (18811 - lit("14.093") * t)
    # mu_R relative to pure crystal must not exceed D.
    assert d - r > 0 and k < 0 and r < 0
    return d - r


def values(name, W, band=10, more=0, lower=523, w=None, u=None):
    if w is None:
        w = I(1) / 3
    if u is None:
        u = I(9) / (5 if W else 4)
    h = lit("714.15") + lit(band) + lit(more)
    l = (
        (lit("713.15") if lower == 523 else lit("714.15"))
        - lit(band)
        - (lit(more) if lower == 523 else 0)
    )
    y = B if lower == 523 else A
    # Both upper tests are at one common temperature to preserve cancellation.
    p = (4 + w) / (5 + u)
    q = 1 - p
    z, v, x = along(1 + u), along(-4), along(w)
    assert min(z) > 0 and v[0].a <= 0 <= v[0].b and min(v[1:]) > 0
    # v_L = 0 exactly by 5*.4 - 4*.5 = 0.
    v[0] = I(0)
    assert max(abs(p * i + q * j - k) for i, j, k in zip(z, v, x)) < lit("1e-25")
    margin = support(y, l, W)

    def dry(t):
        return excess_drive("LKR", x, t, name) - mix_plane(y, x, t, W)

    ha = excess_drive("LKR", A, h, name, z) - mix_plane(z, z, h, W)
    hb = excess_drive("LKR", B, h, name, v) - mix_plane(v, v, h, W)
    lo = dry(l)
    hi = dry(h)
    witness = p * ha + q * hb
    cost = p * mix_plane(z, z, h, W) + q * mix_plane(v, v, h, W) - mix_plane(y, x, h, W)
    gap = witness - hi
    liquid = gap + cost
    j = (
        p * g_and_tangent("LKR", A, h, name, z)
        + q * g_and_tangent("LKR", B, h, name, v)
        - g_and_tangent("LKR", x, h, name)
    )
    assert abs(j - liquid) < lit("1e-24")
    c = (p * (1 + 2 * u) - w**2) / 2
    U = gap - (lo - hi)
    V = gap - (lo * h / l - hi)
    assert abs(U - witness + lo) < lit("1e-24")
    assert abs(V - witness + lo * h / l) < lit("1e-24")
    for number in (U, V, j, gap):
        assert float(number.delta) < 1.0e-20
    return dict(
        model=name,
        crystal="collective" if W else "regular",
        lower=lower,
        band=band,
        extra_523=more,
        hot=val(h),
        cold=val(l),
        probe_A=fmt(z),
        probe_B=fmt(v),
        trial=fmt(x),
        p=val(p),
        weight=val(w),
        tau_A=val(u),
        constant=val(c),
        solid_margin=val(margin),
        high_A=val(ha),
        high_B=val(hb),
        witness=val(witness),
        low_drive=val(lo),
        high_drive=val(hi),
        liquid_bend=val(liquid),
        solid_bend=val(cost),
        exact_curvature=val(liquid / (h * RR * c)),
        min_drop_J=val(gap),
        min_entropy=val(gap / (h - l)),
        actual_entropy=val((lo - hi) / (h - l)),
        min_enthalpy=val(gap * l / (h - l)),
        actual_enthalpy=val((lo * h - hi * l) / (h - l)),
        entropic_gap=val(U),
        enthalpic_gap=val(V),
        excludes_affine_energy=int(U > 0),
        excludes_affine_entropy=int(V > 0),
        min_softening_energy=val(U / (h * RR * c)),
        min_softening_entropy=val(V / (h * RR * c)),
        min_added_H=val(V * l / (h - l)),
    )


def sweep():
    rows = []
    for m, c, j in product(["study38", "SP"], [False, True], [523, 517]):
        for band, extra in [
            (10, 0),
            (10, 10),
            (11, 0),
            (12, 0),
            (14, 0),
            (15, 0),
            (17, 0),
            (18, 0),
            (20, 0),
            (21, 0),
        ]:
            r = values(m, c, band, extra, j)
            rows.append(r)
    save(OUT / "thermal_strip.csv", rows)
    return rows


if __name__ == "__main__":
    for r in sweep():
        if r["band"] == 10 and r["extra_523"] == 0:
            print(
                *(
                    round(r[k], 5) if isinstance(r[k], float) else r[k]
                    for k in [
                        "model",
                        "crystal",
                        "lower",
                        "exact_curvature",
                        "min_entropy",
                        "actual_entropy",
                        "min_enthalpy",
                        "actual_enthalpy",
                        "entropic_gap",
                        "enthalpic_gap",
                        "min_softening_entropy",
                    ]
                )
            )
