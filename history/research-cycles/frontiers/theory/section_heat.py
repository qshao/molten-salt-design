"""Recheck the 10c exclusion without a liquid reference, using partial Hmix only."""

import pandas as pd
from interval import (
    I,
    IR,
    standards,
    dec,
    N,
    exp,
    log,
    sqrt,
    diff,
    minus,
    down,
    up,
    dot,
    OUT,
)
from section import one
from pathbound import window
from stress import bounds
from base import vertices

m = I(".30")
M = I("1.60")


def signs(B=4500):
    r = (M - m) / (2 * sqrt(m * M))
    rows = []
    for t in range(830, 1050, 5):
        lo = I(t)
        hi = I(t + 5)
        h = []
        for _, a, b, c, e, k0 in standards(N):
            assert -2 * c * hi - e > 0 and k0 <= 0
            L = a - c * lo**2 - e * lo + 2 * k0 / lo
            H = a - c * hi**2 - e * hi + 2 * k0 / hi
            h.append(I([L.a, H.b]) + I([-B, B]))
        assert min(h) > 0
        for k, u, H in vertices(N):
            if k == "N":
                continue
            w = list(map(dec, u))
            p = w[0]
            # tau/sqrt(V) is monotone, maximize its absolute value at an endpoint.
            b = max(
                (abs(w[1] - (1 - p) * v) / sqrt(v * (1 - v))).b
                for v in (I(".384"), I(".403"))
            )
            vals = []
            for j in range(0, 420, 2):
                n = I([j, j + 2]) / 1000
                val = dot(w, h) - dec(H) - h[0] * (p - n + r * sqrt(n) * b) / (1 - n)
                vals.append(down(val))
            rows.append(dict(B=B, lo=t, phase=k, margin=min(vals)))
    f = pd.DataFrame(rows)
    print(f.groupby("phase").margin.min())
    assert min(f.margin) > 0
    f.to_csv(OUT / "section_heat_signs.csv", index=False)


def examine(shift, px, axes, B, gap):
    z, v, t = window(shift, px, axes)
    assert z > I(".384") and z < I(".403") and v > I(".384") and v < I(".403")
    n = I(".42")
    x = I(".22") + I([-1, 1]) * dec(shift)
    yy = [[n, (1 - n) * a, (1 - n) * (1 - a)] for a in (v.a, v.b)]
    xx = [[a, (1 - a) * b, (1 - a) * (1 - b)] for a in (x.a, x.b) for b in (z.a, z.b)]
    sN = m * log(n / x) - (M - m) * bounds(yy, xx)[0]
    rows = []
    for j in range(202):
        p = I(833) + I(j) / 10
        q = p + I(".1")
        te = I([p.a, q.b])
        U = p + I(str(gap))
        assert U < t - 10
        a = exp(-24770 / (IR * te))
        b = (1 - a) * exp(-10448 / (IR * te))
        assert a < I(".05") and b < I(".25")
        r = [I(0), log(1 - a), log(1 - b)]
        lower, upper = [minus(diff(N, val), diff(N, U)) for val in (q, p)]
        loss = [
            I([u.a, w.b]) + I([-B, B]) * (1 / te - 1 / U) / IR
            for u, w in zip(lower, upper)
        ]
        assert min(loss) > 0
        rec = one(x, z, v, loss, r, 10, m, M, U)
        rows.append(
            dict(
                shift=shift,
                pixels=px,
                axes=axes,
                B=B,
                gap=gap,
                j=j,
                check_T=up(U),
                slack=down(sN - loss[0]),
                **rec,
            )
        )
    return pd.DataFrame(rows)


def run():
    signs()
    trials = [
        (0, 0, 0, 4500, 12),
        (0.005, 0, 0, 3500, 18),
        (0.005, 2, 0, 1500, 16.8),
        (0, 2, 2, 2200, 15.8),
        (0.0025, 2, 2, 750, 15.8),
        (0.005, 2, 2, 0, 15.8),
    ]
    ff = []
    for trial in trials:
        f = examine(*trial)
        print(trial, min(f.slack), max(f.K), max(f.Cs), max(f.check_T), flush=True)
        success = min(f.slack) > 0 and max(f.K) < 0 and max(f.Cs) < 0
        assert success == (trial != trials[-1])
        f["certified"] = success
        ff.append(f)
    pd.concat(ff).to_csv(OUT / "section_heat.csv", index=False)


if __name__ == "__main__":
    run()
