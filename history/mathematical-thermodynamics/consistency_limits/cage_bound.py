"""Recompute a conservative continuous lower bound for the additive and directional pair laws.

All interval calculations use the companion certificate's outward-rounded
mpmath operators and its pure, pair, spin and path bounds. See proof.md.
"""

from base27 import PARAMS, R, save
from population import BASE, ETA, PURE_CP
from certify import ivm, scalar, TMIN, thermal_boxes, box, sqrt
from envelope import BOXES, CAP, MOTIF, response, motif, pair_bound
from field_bound import path_bounds
from environment import ANCHOR_T

ZERO, ONE = ivm(0), ivm(1)
SPECS = [
    ("pair", 0, ".395", ".365"),
    ("trace", 1, ".41", ".385"),
    ("dipole", 4, ".449", ".406"),
]


def prob(a, n):
    return n * a * (1 - a) ** (n - 1)


def one(a, n):
    q = 1 - a
    b = prob(a, n)
    # B=Pr[N=1]. The maximum over a is at a=1/n.
    top = (1 - ONE / n) ** (n - 1)
    d = n * q ** (n - 2) * (n * a - 1)
    dd = n * (n - 1) * q ** (n - 3) * (2 - n * a)
    return box(b.a, min(b.b, top.b)), d, dd


def local(a, k, n, r, ell):
    b = box(max(ZERO, (1 - a - k).a), (1 - a - k).b)
    v = a * k
    m, da, dda = one(a, n)
    q, dk, ddk = one(k, n)
    y = n - 2
    f = ell * n * (n - 1) * b ** (n - 4)
    overlap = v * f * b * b
    p = (2 + ell) - (1 + ell) * (m + q) + overlap
    z = (1 + ell) * (m + q - prob(r, n) - prob(1 - r, n)) - overlap
    assert p.a > 0
    da = (1 + ell) * da + f * k * b * (b - y * a)
    dk = (1 + ell) * dk + f * a * b * (b - y * k)
    dda = (1 + ell) * dda + f * y * k * ((y - 1) * a - 2 * b)
    ddk = (1 + ell) * ddk + f * y * a * ((y - 1) * k - 2 * b)
    dak = f * (b * b - y * (a + k) * b + y * (y - 1) * v)
    va = v * (a + k - 4 * v)
    vp = a * b * da**2 + k * b * dk**2 + v * (da - dk) ** 2
    c = v * ((1 - 2 * a) * da + (1 - 2 * k) * dk)
    spread = sqrt(v * (1 - a) * (1 - k))
    slope = sqrt(va.b * vp.b)
    first = max(ZERO, (z * (spread + v)).b, (-z * (spread - v)).b)
    second = max(ZERO, (z * (spread - v)).b, (-z * (spread + v)).b)
    up = v * (max(ZERO, dda.b) * a * (1 - a) + max(ZERO, ddk.b) * k * (1 - k))
    down = v * (max(ZERO, -dda.a) * a * (1 - a) + max(ZERO, -ddk.a) * k * (1 - k))
    up += v * max(ZERO, (dak * (spread - v)).b, (-dak * (spread + v)).b)
    down += v * max(ZERO, (dak * (spread + v)).b, (-dak * (spread - v)).b)
    U = first + slope + c + up + CAP * v * vp / p
    L = second + slope - c + down
    return U.b, L.b, min(ivm(".25"), (b * (1 - b)).b)


def check(x, y, d, n, r, scales, limits, depth=0):
    if x + y > 1 or y > x:
        return 0, ZERO, ZERO
    a, k = box(x, min(1 - y, x + d)), box(y, min(1 - x, y + d))
    ell, POS, NEG = limits
    u, v, bvar = local(a, k, n, r, ell)
    pos = max((p * u + coef * bvar / 2).b for p, q, coef in scales)
    neg = max((q * v + coef * bvar / 2).b for p, q, coef in scales)
    if pos < POS and neg < NEG:
        return 1, pos, neg
    if depth > 13:
        raise ArithmeticError((a, k, n, pos, neg))
    h = d / 2
    subs = [
        check(x + i * h, y + j * h, h, n, r, scales, limits, depth + 1)
        for i in (0, 1)
        for j in (0, 1)
    ]
    return sum(v[0] for v in subs), max(v[1] for v in subs), max(v[2] for v in subs)


def certify(name, ell, positive, negative):
    POS, NEG = ivm(positive), ivm(negative)
    w = [scalar(b) ** scalar(ETA) for b in BASE]
    assert max(w) == w[2]
    r = w[0] / (w[0] + w[2])
    M = 2 + ell
    normal = min(
        (M - (1 + ell) * (prob(r, n) + prob(1 - r, n))).a for n in range(6, 14)
    )
    assert normal > ivm("1.80")
    scale = 2 * (1 / w[0] + 1 / w[2]) * w[2]
    u, h, j = PARAMS
    assert min(PURE_CP) > 64
    thermal_boxes()
    v1, v2 = path_bounds()
    # In the equal-composition binary, the joint overlap vanishes.
    top = M / normal
    dr = (M * v1 + top * (M - normal) * v1) / normal
    ddr = (M * v2 + top * (M - normal) * v2 + 2 * dr * (M - normal) * v1) / normal
    bounds = []
    factors = []
    total = 0
    for spec in BOXES:
        u0, u1, h0, h1, j0, j1, coef = spec
        mask = (h > h0) & (h <= h1)
        assert (u[mask] >= u0).all() and (u[mask] <= u1).all()
        assert (j[mask] >= j0).all() and (j[mask] <= j1).all()
        total += mask.sum()
        loss = pair_bound(w, spec)
        cp = 60 - scale / 4 * scalar(R) * h1 / TMIN * (dr + ddr)
        assert cp > ivm("49")
        factors.append(
            (
                scale * h1 / TMIN / normal,
                scale * h1 / scalar(ANCHOR_T) / normal,
                ivm(coef),
            )
        )
        bounds.append([name, *spec, mask.sum(), float(loss), float(cp.a)])
    assert total == 441
    resp = response()
    mix = motif()
    rows = []
    for n in range(6, 14):
        count, p, q = check(ZERO, ZERO, ONE, n, r, factors, (ell, POS, NEG))
        rows.append([name, n, count, float(p), float(q)])
    margin = 1 - POS - NEG - MOTIF
    assert margin > ivm(".00499")
    print(name, sum(q[2] for q in rows), float(margin.a), flush=True)
    return (
        bounds,
        rows,
        [
            name,
            *[
                float(a)
                for a in (resp, mix, POS.b, NEG.b, margin.a, normal, dr.b, ddr.b)
            ],
        ],
    )


def main():
    boxes = []
    counts = []
    margins = []
    for spec in SPECS:
        b, c, m = certify(*spec)
        boxes.extend(b)
        counts.extend(c)
        margins.append(m)
    save(
        "cage_boxes",
        "gate U_min U_max h_min h_max J_min J_max bound cases pair_loss cp_floor",
        boxes,
    )
    save("cage_paths", "gate n cells direct reversed", counts)
    save(
        "cage_certificate",
        "gate susceptibility motif direct reversed margin min_ref d_bound dd_bound",
        margins,
    )


if __name__ == "__main__":
    main()
