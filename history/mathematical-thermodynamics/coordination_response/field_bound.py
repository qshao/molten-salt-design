"""Additional interval bounds for the weighted mixed-neighborhood field hypothesis.

The contact weights are fixed in this proof. The probabilities depend on T.
"""

from certify import (
    ivm,
    box,
    sqrt,
    scalar,
    exp,
    projection,
    thermal_boxes,
    mag,
    TMIN,
    TMAX,
    pieces,
    motif_bound,
)
from population import ETA, BASE, GAP, TSTAR, EDGES, MEAN
from probe import LI_K, R
from intervals import save


def local_loss(a, k, n):
    """Conservative curvature loss on the weighted composition simplex."""
    b = box(max(ivm(0), (1 - a - k).a), min(ivm(1), (1 - a - k).b))
    ab = a * k
    p = 1 - (1 - a) ** n - (1 - k) ** n + b**n
    # For fixed n the largest probability is at a=k=1/2.
    p = box(max(ivm(0), p.a), min(ivm(1) - ivm(2) ** (1 - n), p.b))
    var = ab * (a + k - 4 * ab)
    slope = 2 * sqrt(var.b * n * p.b * (1 - p.a))
    curvature = ab * n * (n - 1) * b ** (n - 1) * (1 - b)
    field = ab * n * (1 - p)
    return ((1 - p) / 2 + slope + curvature + field).b


def subdivide(ax, kx, dx, n, limit, depth=0):
    if ax + kx > 1:
        return 0, ivm(0)
    a = box(ax, min(1 - kx, ax + dx))
    k = box(kx, min(1 - ax, kx + dx))
    z = local_loss(a, k, n)
    if z < limit:
        return 1, z
    if depth > 14:
        raise ArithmeticError((ax, kx, n, z))
    y = dx / 2
    results = [
        subdivide(ax + i * y, kx + j * y, y, n, limit, depth + 1) for i in (0, 1) for j in (0, 1)
    ]
    return sum(q for q, v in results), max(v for q, v in results)


def paths(t):
    """Site-biased probabilities and first two ln(T) derivatives."""
    groups = []
    for i in (0, 2):
        start, edges = EDGES[i]
        gap = scalar(GAP[i])
        a = gap / t
        weight = gap * (1 / scalar(TSTAR) - 1 / t)
        n = range(start, start + len(edges) - 1)
        r = [
            k * (lower - u) * exp(weight * (k - scalar(MEAN[i])))
            for k, lower, u in zip(n, edges, edges[1:])
        ]
        total = sum(r)
        p = [b / total for b in r]
        mean = sum((k - start) * v for k, v in zip(n, p)) + start
        diff = [a * (k - mean) for k in n]
        var = sum(v * c * c for v, c in zip(p, diff))
        groups.append([(v, v * c, v * (c * c - c - var)) for v, c in zip(p, diff)])
    q = [[ivm(0) for _ in range(3)] for _ in range(8)]
    for i, (p, p1, p2) in enumerate(groups[0]):
        for j, (r, r1, r2) in enumerate(groups[1]):
            z = q[i + j]
            z[0] += p * r
            z[1] += p1 * r + p * r1
            z[2] += p2 * r + 2 * p1 * r1 + p * r2
    return q


def path_bounds():
    # Sum of each derivative over n is zero. Total variation bounds
    # expectations against any availability function in [0,1].
    best = [ivm(0)] * 2
    for t in pieces(TMIN, TMAX, 256):
        q = paths(t)
        for j in (0, 1):
            v = sum(mag(z[j + 1]) for z in q) / 2
            best[j] = max(best[j], v.b)
    return best


def run():
    w = [scalar(b) ** scalar(ETA) for b in BASE]
    r = w[0] / (w[0] + w[2])
    assert max(w) == w[2]
    normal = 1 - r**6 - (1 - r) ** 6
    assert normal > ivm(".965")
    for n in range(6, 14):
        assert r**n + (1 - r) ** n < 2 * ivm(2) ** (1 - n)
    pair = ivm(".30")
    projection(thermal_boxes(), w, w, pair)
    motif = motif_bound()
    scale = 2 * (1 / w[0] + 1 / w[2]) * w[2]
    assert scale < ivm("4.37")
    limit = ivm("1.44")
    check = []
    for n in range(6, 14):
        nboxes, v = subdivide(ivm(0), ivm(0), ivm(1), n, limit)
        check.append([n, nboxes, float(v)])
    save("path_bound", "n boxes loss_upper", check)
    loss = limit * scale * scalar(LI_K.h) / TMIN / normal
    margin = 1 - pair - motif - loss
    assert margin > ivm(".03")
    v1, v2 = path_bounds()
    dr = (v1 + (1 - normal) * v1 / normal) / normal
    ddr = (v2 + 2 * dr * (1 - normal) * v1 + (1 - normal) * v2 / normal) / normal
    cp_loss = scale / 4 * scalar(R) * scalar(LI_K.h) / TMIN * (dr + ddr)
    assert cp_loss < 10
    save(
        "field_bound",
        "q_min scale max_curvature_loss margin TV1 TV2 response_1 response_2 C_loss Cp_floor",
        [
            [
                float(v)
                for v in [
                    normal.a,
                    scale.b,
                    loss.b,
                    margin.a,
                    v1,
                    v2,
                    dr.b,
                    ddr.b,
                    cp_loss.b,
                    (60 - cp_loss).a,
                ]
            ]
        ],
    )


if __name__ == "__main__":
    run()
