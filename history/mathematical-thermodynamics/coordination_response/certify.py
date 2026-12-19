"""Interval checks for the central homogeneous-liquid composition and heat bounds.

Read certificate.md alongside this script. Inputs from the model are widened
before evaluation. The temperature bracketing below uses no fitted curve.
"""

from itertools import product
from functools import lru_cache

from mpmath import iv
from intervals import save
from population import EDGES, GAP, TSTAR, MEAN, ETA, BASE, DENSITY, RAW, RELAX
from probe import FLINAK, R, LI_K

iv.dps = 30
ivm = iv.mpf
sqrt, log, exp = iv.sqrt, iv.log, iv.exp
L = ivm("1.59")
TMIN = ivm(732)  # includes small excursions for ternary roots
TMAX = ivm(1360)
KLOW, KHI = ivm("-1.44"), ivm(".15")
CONF = ((-1.44, -0.14), (-1.44, -0.44), (0.11, 0.15))


def bound(x):
    return ivm([x.a, x.b])


def scalar(x):
    return ivm(float(x)) + ivm(["-1e-11", "1e-11"])


def box(lo, hi):
    return ivm([lo, hi])


def pieces(lo, hi, n):
    for k in range(n):
        yield box((lo + (hi - lo) * k / n).a, (lo + (hi - lo) * (k + 1) / n).b)


def extremal(terms):
    terms = list(terms)
    return box(min(x.a for x in terms), max(x.b for x in terms))


def mag(value):
    return abs(value).b


def ordered(t):
    # Isolate the positive spin root. tanh is strictly concave here.
    h, j = scalar(LI_K.h), scalar(LI_K.j)
    lo, hi = ivm(0), ivm(1)
    for _ in range(31):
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
    v = 1 - m * m
    assert 1 - j * v / t > 0
    return m, y


@lru_cache(maxsize=256)
def binary_values(n):
    # n is an integer temperature. All interval subdivisions share endpoints.
    t = ivm(n)
    m, y = ordered(t)
    r = scalar(R)
    f = scalar(LI_K.u) / (r * t) + scalar(LI_K.j) * m * m / (2 * t) - log((exp(y) + exp(-y)) / 2)
    for aa, bb in LI_K.modes:
        f += log((1 - exp(-scalar(aa) / t)) / (1 - exp(-scalar(bb) / t)))
    ans = []
    for i, pair in enumerate(FLINAK.pairs):
        if i == 1:
            ans.append(2 * f)
            continue
        c = scalar(pair.c or 0)
        h = scalar(pair.u) + c * (t - 1000)
        g = h - t * (scalar(pair.s) + c * log(t / 1000))
        ans.append(2 * g / (r * t))
    return ans


def thermal_boxes():
    rows = []
    # Every equimolar H is negative, so d[G/(RT)]/dT > 0.
    r = scalar(R)
    dt = box(TMIN, TMAX)
    p = FLINAK.pairs[0]
    assert scalar(p.u) + scalar(p.c) * (dt - 1000) < 0
    assert scalar(FLINAK.pairs[2].u) < 0
    vib = sum(mag(scalar(a) - scalar(b)) for a, b in LI_K.modes) * r
    assert scalar(LI_K.u) + vib < 0
    for lo in range(732, 1360, 4):
        a, b = binary_values(lo), binary_values(lo + 4)
        values = [box(u.a, v.b) for u, v in zip(a, b)]
        for u in values:
            assert u > KLOW and u < KHI
        rows.append(values)
    cp = []
    for t in pieces(TMIN, TMAX, 64):
        h = 0
        for aa, bb in LI_K.modes:
            for sign, q in [(1, aa), (-1, bb)]:
                z = scalar(q) / t
                h += sign * r * (z / (exp(z / 2) - exp(-z / 2))) ** 2
        cp.append(h)
    assert min(h.a for h in cp) > -2
    return rows


def motif_bound():
    limit = ivm(".15")
    for k in pieces(ivm(0), ivm(1), 2048):
        c = abs(20 * scalar(FLINAK.motif[1])) / 4
        first = c * max(ivm(0), (6 * k - 24 * k**2 + 20 * k**3).b) * k * (1 - k)
        second = c * mag(3 - 4 * k) * k * k * sqrt(k) * (1 - k)
        assert first + second < limit
    return limit


def projection(cells, lo, hi, limit):
    # Positive definite on the two-dimensional plane sum(v)=0.
    # Dependence affine in the three inverse weights => test all 8 vertices.
    for a, b, c in product(*[(ivm(1) / lower_edge, ivm(1) / h) for lower_edge, h in zip(lo, hi)]):
        e = 2 * limit / max(hi)
        for k01, k02, k12 in cells:
            u01 = k01 * (a + b)
            u02 = k02 * (a + c)
            u12 = k12 * (b + c)
            h11 = 2 * (e - u02)
            h22 = 2 * (e - u12)
            h12 = e + u01 - u02 - u12
            assert h11 > 0 and h22 > 0 and h11 * h22 > h12 * h12


def population(i, theta):
    n, e = EDGES[i]
    ns = [ivm(k) for k in range(n, n + len(e) - 1)]
    b = [
        (h - lower_edge) * exp((k - scalar(MEAN[i])) * theta)
        for k, h, lower_edge in zip(ns, e, e[1:])
    ]
    total = sum(b)
    z = sum(v * k for v, k in zip(b, ns)) / total
    var = sum(v * (k - z) ** 2 for v, k in zip(b, ns)) / total
    third = sum(v * (k - z) ** 3 for v, k in zip(b, ns)) / total
    return z, var, third


def features(raw):
    eta = scalar(ETA)
    vals = []
    for i, (n, e) in enumerate(EDGES):
        c = ivm(1) if raw else scalar(BASE[i]) / scalar(MEAN[i])
        p = eta * (n * c) ** eta / n
        q = (1 - eta) * p / n
        vals.append([n, c, p, q, (n * c) ** eta, ivm(4) / (len(e) - 2) ** 2])
    floor = min(v[4].a for v in vals)
    # Reject a second local solution anywhere on the interior of the supports.
    diag = [a - q * L / floor for n, c, p, q, low, a in vals]
    assert min(v.a for v in diag) > 0
    r = 2 * L / floor**2 * max((v[2] ** 2 / a).b for v, a in zip(vals, diag))
    assert r < 1
    margin = (1 - r) * min(v.a for v in diag)
    local = []
    for i, (n, c, p, q, _, _) in enumerate(vals):
        ref = scalar(GAP[i]) * (1 / scalar(TSTAR) - 1 / box(TMIN, TMAX))
        if not raw:
            ref = box(-mag(ref), mag(ref))
        span = p * L / floor
        theta = ref + box(-span.b, span.b)
        # Strict monotonicity dz/dtheta=Var makes endpoint evaluation sufficient.
        z = box(population(i, theta.a)[0].a, population(i, theta.b)[0].b)
        w = (z * c) ** eta
        high = max(population(i, u)[1].b for u in pieces(theta.a, theta.b, 160))
        p = (eta * (z.a * c) ** eta / z.a).b
        q = ((1 - eta) * p / z.a).b
        local.append((w.a, w.b, p, q, high))
    return local, margin


def heat_bounds():
    """Bound reference fluctuations and logarithmic derivatives in the prescribed models."""
    result = []
    for i in range(3):
        cp = []
        dw = []
        ddw = []
        eta = scalar(ETA)
        for t in pieces(TMIN, TMAX, 250):
            for direction in (-1, 1):
                gap = direction * scalar(GAP[i])
                z, v, k = population(i, gap * (1 / scalar(TSTAR) - 1 / t))
                sc = gap / t
                cp.append(scalar(R) * sc * sc * v)
                dz = v * sc
                ddz = k * sc**2 - dz
                dw.append(eta * dz / z)
                ddw.append(eta * (ddz / z + (eta - 1) * (dz / z) ** 2))
            a, b = map(scalar, DENSITY[i])
            s = -b * t / (a - b * t)
            dw.append(eta * s)
            ddw.append(eta * (s + (eta - 1) * s**2))
        assert max(map(mag, dw)) < ivm(".30")
        assert max(map(mag, ddw)) < ivm(".50")
        result.append(max(v.b for v in cp))
    return result


def run():
    cells = thermal_boxes()
    motif = motif_bound()
    cp = heat_bounds()
    assert max(cp) < 45
    out = []
    for raw, model in [(False, RELAX), (True, RAW)]:
        vals, margin = features(raw)
        lows = [1.98, 2.23, 2.66] if raw else [1.65, 1.85, 1.90]
        highs = [2.18, 2.58, 3.0] if raw else [1.95, 2.22, 2.34]
        # Widen to include fixed, density, tilted, reverse and single-ion controls.
        for i, (a, b, p, q, v) in enumerate(vals):
            assert a > lows[i] and b < highs[i], (i, a, b)
            if not raw:
                c, d = map(scalar, DENSITY[i])
                wt = (
                    scalar(BASE[i]) * (c - d * box(TMIN, TMAX)) / (c - d * scalar(TSTAR))
                ) ** scalar(ETA)
                assert wt > lows[i] and wt < highs[i], wt
        lo, hi = list(map(ivm, lows)), list(map(ivm, highs))
        pair = ivm(".41")
        projection(cells, lo, hi, pair)
        d = min(lo)
        a = [1 / v - q * L / d for _, _, p, q, v in vals]
        assert min(a) > 0
        r = 2 * L / d**2 * max((z[2] ** 2 / b).b for z, b in zip(vals, a))
        assert r < 1
        k = max((z[2] ** 2 / (b * d * w)).b for z, b, w in zip(vals, a, lo)) / (1 - r)
        ratio = max(hi) / d
        cost = k * (L / 2 * (sqrt(1 + ratio) + ratio - 1)) ** 2
        curvature = 1 - cost - pair - motif
        assert curvature > 0
        out.append(
            [
                model.name,
                float(margin.a),
                *[float(z[-1]) for z in vals],
                *[float(q) for q in cp],
                float(pair.b),
                float(motif.b),
                float(cost.b),
                float(curvature.a),
            ]
        )
    save(
        "certificate",
        "family site_floor max_vLi max_vNa max_vK max_CLi max_CNa max_CK loss_pair loss_motif loss_relaxation margin",
        out,
    )


if __name__ == "__main__":
    run()
