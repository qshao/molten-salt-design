"""Two-sided curvature bounds for the temperature-anchored field model."""

from certify import ivm, box, scalar, sqrt, TMIN, thermal_boxes, projection, motif_bound
from population import ETA, BASE
from probe import LI_K
from environment import ANCHOR_T
from intervals import save

PLUS = ivm(".94")
MINUS = ivm(".48")


def local(a, k, n, r, response=1):
    zero, one = ivm(0), ivm(1)
    b = box(max(zero, (1 - a - k).a), min(one, (1 - a - k).b))
    prod = a * k
    p = 1 - (1 - a) ** n - (1 - k) ** n + b**n
    p = box(max(zero, p.a), min(one - ivm(2) ** (1 - n), p.b))
    p0 = 1 - r**n - (1 - r) ** n
    da = n * ((1 - a) ** (n - 1) - b ** (n - 1))
    dk = n * ((1 - k) ** (n - 1) - b ** (n - 1))
    # A constrained derivative is represented by a centered categorical gradient.
    # Both partials are nonnegative and decrease when the other label is rarer.
    da, dk = box(max(zero, da.a), da.b), box(max(zero, dk.a), dk.b)
    va = prod * (a + k - 4 * prod)
    vp = a * da**2 + k * dk**2 - (a * da + k * dk) ** 2
    vpmax = min(
        vp.b,
        (n * p * (1 - p)).b,
        (a * b * da**2 + k * b * dk**2 + prod * (da - dk) ** 2).b,
    )
    cov = prod * ((1 - 2 * a) * da + (1 - 2 * k) * dk)
    slope = sqrt(va.b * vpmax)
    spread = sqrt(prod * (1 - a) * (1 - k))
    d = p0 - p
    first = max(zero, (d * (spread + prod)).b, (-d * (spread - prod)).b)
    second = max(zero, (d * (spread - prod)).b, (-d * (spread + prod)).b)
    up = prod * n * (n - 1) * b ** (n - 1) * (1 - b)
    down = prod * n * (n - 1) * (a * (1 - a) ** (n - 1) + k * (1 - k) ** (n - 1))
    susceptibility = n * (1 - p.a)
    if p.a > 0:
        susceptibility = min(susceptibility.b, (vpmax / p.a).b)
    return (first + slope + cov + up + prod * response * susceptibility).b, (
        second + slope - cov + down
    ).b


def check(x, y, d, n, r, depth=0):
    if x + y > 1:
        return 0, ivm(0), ivm(0)
    a, k = box(x, min(1 - y, x + d)), box(y, min(1 - x, y + d))
    u, v = local(a, k, n, r)
    if u < PLUS and v < MINUS:
        return 1, u, v
    if depth > 14:
        raise ArithmeticError((a, k, u, v))
    h = d / 2
    cells = [
        check(x + i * h, y + j * h, h, n, r, depth + 1)
        for i in range(2)
        for j in range(2)
    ]
    return sum(z[0] for z in cells), max(z[1] for z in cells), max(z[2] for z in cells)


def run():
    w = [scalar(b) ** scalar(ETA) for b in BASE]
    r = w[0] / (w[0] + w[2])
    assert max(w) == w[2]
    normal = 1 - r**6 - (1 - r) ** 6
    pair = ivm(".30")
    projection(thermal_boxes(), w, w, pair)
    mix = motif_bound()
    scale = 2 * (1 / w[0] + 1 / w[2]) * w[2] * scalar(LI_K.h) / normal
    result = []
    for n in range(6, 14):
        count, p, q = check(ivm(0), ivm(0), ivm(1), n, r)
        result.append([n, count, float(p), float(q)])
    save("anchored_paths", "n cells loss_direct loss_reversed", result)
    direct = scale * PLUS / TMIN
    offset = scale * MINUS / scalar(ANCHOR_T)
    total = direct + offset
    margin = 1 - pair - mix - total
    assert margin > ivm(".045")
    save(
        "anchored_bound",
        "direct reversed total margin",
        [[float(z) for z in (direct.b, offset.b, total.b, margin.a)]],
    )


if __name__ == "__main__":
    run()
