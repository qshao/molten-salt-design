"""Interval cover of liquid stability over all 441 inherited scenarios."""

from certify import (
    ivm,
    scalar,
    box,
    sqrt,
    mag,
    exp,
    log,
    pieces,
    TMIN,
    TMAX,
    binary_values,
    thermal_boxes,
)
from anchored_bound import local
from environment import ANCHOR_T
from field_bound import path_bounds
from population import ETA, BASE, PURE_CP
from probe import LI_K, R, FLINAK, scenarios
from intervals import save

# U_min, U_max, h_min, h_max, J_min, J_max, permitted pair coefficient
BOXES = [
    (-3965, -3520, 21, 95, 980, 1196, "1.25"),
    (-3740, -3616, 95, 105, 980, 1027, "1.04"),
]
CAP = ivm(".32")
DIRECT = ivm(".54")
REVERSE = ivm(".305")
MOTIF = ivm(".14")


def response():
    # Bound H dm/dH on the positive branch. Substitute J/T >= 0.72
    # using monotonicity, then bound atanh(m) near m = 1 separately.
    s = ivm(".72")
    assert ivm(980) / TMAX > s
    limit = ivm(".99")
    best = ivm(0)
    for m in pieces(ivm(0), limit, 1024):
        v = 1 - m * m
        u = (log((1 + m) / (1 - m)) / 2 - s * m) * v / (1 - s * v)
        best = max(best, u.b)
    d = 1 - limit
    assert log(2 / d) > 1
    best = max(best, (d * log(2 / d) / (1 - 2 * s * d)).b)
    assert best < CAP
    return best


def motif():
    best = ivm(0)
    for k in pieces(ivm(0), ivm(1), 2048):
        c = abs(20 * scalar(FLINAK.motif[1])) / 4
        first = c * max(ivm(0), (6 * k - 24 * k**2 + 20 * k**3).b) * k * (1 - k)
        second = c * mag(3 - 4 * k) * k * k * sqrt(k) * (1 - k)
        best = max(best, (first + second).b)
    assert best < MOTIF
    return best


def lk(t, u, h, j):
    t, u, h, j = map(ivm, (t, u, h, j))
    lo, hi = ivm(0), ivm(1)
    for _ in range(20):
        m = (lo + hi) / 2
        z = exp(-2 * (h + j * m) / t)
        sign = (1 - z) / (1 + z) - m
        if sign > 0:
            lo = m
        elif sign < 0:
            hi = m
        else:
            raise ArithmeticError("Ambiguous interval bisection")
    m = box(lo, hi)
    y = (h + j * m) / t
    g = u / (scalar(R) * t) + j * m * m / (2 * t) - log((exp(y) + exp(-y)) / 2)
    for aa, bb in LI_K.modes:
        g += log((1 - exp(-scalar(aa) / t)) / (1 - exp(-scalar(bb) / t)))
    return 2 * g


def pair_bound(w, spec):
    u0, u1, h0, h1, j0, j1, limit = spec
    vib = sum(mag(scalar(a) - scalar(b)) for a, b in LI_K.modes) * scalar(R)
    assert u1 + vib < 0
    best = ivm(0)
    for lo in range(732, 1360, 4):
        hi = lo + 4
        p, q = binary_values(lo), binary_values(hi)
        e = box(p[0].a, q[0].b) * (1 / w[0] + 1 / w[1])
        nak = box(p[2].a, q[2].b) * (1 / w[1] + 1 / w[2])
        lower = lk(lo, u0, h1, j1).a
        upper = lk(hi, u1, h0, j0).b
        assert lower < upper < 0
        # For each endpoint, complete the square in the Li displacement.
        for endpoint in (lower, upper):
            f = endpoint * (1 / w[0] + 1 / w[2])
            loss = 2 * w[2] * (nak + (e - f - nak) ** 2 / (-4 * f))
            best = max(best, loss.b)
    assert best < ivm(limit), best
    return best


def check(x, y, d, n, r, scales, depth=0):
    # Exchange symmetry Li and K for the bounds after applying the perspective.
    if x + y > 1 or y > x:
        return 0, ivm(0), ivm(0)
    a, k = box(x, min(1 - y, x + d)), box(y, min(1 - x, y + d))
    b = box(max(ivm(0), (1 - a - k).a), (1 - a - k).b)
    u, v = local(a, k, n, r, response=CAP)
    share = ivm(".65")
    bvar = min(ivm(".25"), (b * (1 - b)).b)
    pos = max((p * u + share * coef * bvar).b for p, q, coef in scales)
    neg = max((q * v + (1 - share) * coef * bvar).b for p, q, coef in scales)
    if pos < DIRECT and neg < REVERSE:
        return 1, pos, neg
    if depth > 15:
        raise ArithmeticError((a, k, n, pos, neg))
    h = d / 2
    subs = [
        check(x + i * h, y + j * h, h, n, r, scales, depth + 1)
        for i in (0, 1)
        for j in (0, 1)
    ]
    return sum(s[0] for s in subs), max(s[1] for s in subs), max(s[2] for s in subs)


def run():
    w = [scalar(b) ** scalar(ETA) for b in BASE]
    assert max(w) == w[2]
    r = w[0] / (w[0] + w[2])
    normal = 1 - r**6 - (1 - r) ** 6
    scale = 2 * (1 / w[0] + 1 / w[2]) * w[2]
    _, (u, h, j) = scenarios()
    bounds = []
    factors = []
    assert min(PURE_CP) > 64
    thermal_boxes()  # unchanged pairs, plus the -2 J/mol/K band bound
    v1, v2 = path_bounds()
    dr = (v1 + (1 - normal) * v1 / normal) / normal
    ddr = (v2 + 2 * dr * (1 - normal) * v1 + (1 - normal) * v2 / normal) / normal
    total = 0
    for spec in BOXES:
        u0, u1, h0, h1, j0, j1, coef = spec
        mask = (h > h0) & (h <= h1)
        assert (u[mask] >= u0).all() and (u[mask] <= u1).all()
        assert (j[mask] >= j0).all() and (j[mask] <= j1).all()
        total += mask.sum()
        loss = pair_bound(w, spec)
        cp = 60 - scale / 4 * scalar(R) * h1 / TMIN * (dr + ddr)
        assert cp > ivm("53.69")
        factors.append(
            (
                scale * h1 / TMIN / normal,
                scale * h1 / scalar(ANCHOR_T) / normal,
                ivm(coef),
            )
        )
        bounds.append([*spec, mask.sum(), float(loss), float(cp.a)])
    assert total == 441
    save(
        "box_limits",
        "U_min U_max h_min h_max J_min J_max bound cases pair_loss cp_floor",
        bounds,
    )
    resp = response()
    mix = motif()
    rows = []
    for n in range(6, 14):
        count, p, q = check(ivm(0), ivm(0), ivm(1), n, r, factors)
        rows.append([n, count, float(p), float(q)])
        print(n, count, flush=True)
    save("box_paths", "n cells combined_direct combined_reversed", rows)
    margin = 1 - DIRECT - REVERSE - MOTIF
    assert margin > ivm(".0149")
    save(
        "box_margin",
        "susceptibility motif direct reversed margin",
        [[float(a) for a in (resp, mix, DIRECT.b, REVERSE.b, margin.a)]],
    )


if __name__ == "__main__":
    run()
