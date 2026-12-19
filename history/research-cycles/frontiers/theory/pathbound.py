"""Check a temperature cone on the NaF saturation surface."""

from itertools import product
import numpy as np
import pandas as pd
from cotectic import table, thermal_check
from interval import I, IR, down, up, sqrt, exp, OUT


def span(shift):
    return I([-1, 1]) * I(shift)


def window(shift, pixels, axes, nom=I("843")):
    # The ratio extremes over the assay hexagon are at fixed Na fraction.
    z = (I(".308") + span(str(shift))) / I(".78")
    d = span(pixels)
    a = span(axes)

    def interp(x, x0, x1):
        # Corner enumeration preserves common origins for independent axis errors.
        xx = [x + d.a, x + d.b]
        aa = [x0 + a.a, x0 + a.b]
        bb = [x1 + a.a, x1 + a.b]
        vals = [(Q - A) / (B - A) for Q, A, B in product(xx, aa, bb)]
        return I([min(v.a for v in vals), max(v.b for v in vals)])

    v = 1 - interp(I("437.5"), I("141.5"), I(562)) / I("1.16")
    t = 1100 - 300 * interp(I(953), I(687), I("1053.5"))
    return z, v, t


def envelope(f, shift, px, axes, rad, cap, te="843", free=False):
    m = I(".265")
    M = I("1.675")
    r = (M - m) / (2 * sqrt(m * M))
    z, v, t = window(shift, px, axes)
    assert z >= I(".384") and z <= I(".403") and v >= I(".384") and v <= I(".403")
    top = I(te) + rad
    start = I(".22") + I(str(shift))
    g = f[(f.n <= cap) & (f.low < 875)]
    assert cap % 5 == 0 and cap <= 430 and top >= 830
    h = I(float(g.hN_high.max()))
    result = dict(
        shift=shift,
        px=px,
        axes=axes,
        rad=rad,
        cap=cap,
        Te=te,
        vlow=down(v),
        vhigh=up(v),
        zlow=down(z),
        zhigh=up(z),
        target_min=down(t - 10),
    )
    stable = True
    bound = 0
    for sign, direction, keys in [(-1, "down", ["C", "KC"]), (1, "up", ["K", "NK"])]:
        delta = (sign * (v - z)).b
        if delta < 0:
            continue
        beta = I(float(g[[k + "_beta" for k in keys]].max().max())) + I("1e-12")
        # Gronwall for sqrt(n) up to a first exit.
        end = (
            sqrt(start) + r * delta / (2 * sqrt(I(".384") * (1 - I(".384"))))
        ) ** 2 * exp(h * beta * delta / m)
        temp = 1 / (1 / top - IR * beta * delta)
        valid = end < I(cap) / 1000 and temp < 875
        stable = stable and valid
        bound = max(bound, up(temp))
        result.update(
            {
                direction + "_delta": up(delta),
                direction + "_beta": up(beta),
                direction + "_T": up(temp),
                direction + "_n": up(end),
            }
        )
    result.update(
        certified=stable,
        T_bound=bound if stable else None,
        gap=down(t - 10 - I(bound)) if stable else None,
    )
    return result


def summarize(f):
    variants = [
        (0, 0, 0, 0, 240),
        (0, 0, 0, 10, 240),
        (0.005, 0, 0, 10, 280),
        (0.005, 2, 0, 10, 300),
        (0.005, 2, 1, 10, 320),
        (0.005, 2, 2, 10, 380),
        (0, 2, 2, 10, 300),
        (0.0025, 2, 2, 10, 310),
    ]
    rows = [
        envelope(f, s, p, a, r, c, e)
        for e in ("843", "843.15")
        for s, p, a, r, c in variants
    ]
    df = pd.DataFrame(rows)
    assert (df.query("axes==0").gap > 0).all()
    df.to_csv(OUT / "cotectic_bounds.csv", index=False)
    print(
        df[
            [
                "Te",
                "shift",
                "px",
                "axes",
                "rad",
                "cap",
                "down_T",
                "up_T",
                "down_n",
                "up_n",
                "certified",
                "target_min",
                "gap",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    f = table()
    f.to_csv(OUT / "cotectic_slab.csv", index=False)
    summarize(f)
    thermal_check()
