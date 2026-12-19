"""Exact one-contact derivative envelopes. All g, p in RT units."""

from edge_contact import R, np, pd, brentq, FEEDS, EUT, contact, OUT
from count_law import cubic, orig
from caloric import heat
from functools import lru_cache


def means(r):
    # averages of excess k with weights t on left and (1-t) on right
    return -2 * r.gamma[::-1] / r.w**2


def envelope(c, x, lo, hi, L, s, sign, detail=False):
    """For x>=c, maximize sign times int_c^x(s-t) k(t) dt.
    lo/hi left/right normalized moments. s is the trial solid composition.
    """
    assert x >= c and L >= 3 * abs(hi - lo) - 1e-9
    v = (x - c) * (s - (x + c) / 2)
    if x == c:
        return (0.0, [], 0.0) if detail else 0.0
    # eliminate k(c) from the R mean.
    # For t≥c, C(t)=int_t^x(s-v)dv*I(t<x) - v*D(t).
    # For t<c, C=0. D=t²/c² to c, (1-t)²/(1-c)² after c.
    # Integrals weighted by sign. Atoms of C/D are 0 at left, -v at right.
    if L < 1.0e-14:
        return sign * v * hi
    required = (1 / 3 + (hi - lo) / L) / 2
    required = min(1 / 3, max(0.0, required))
    outside = (1 - x) ** 3 / (3 * (1 - c) ** 2)
    nodes = [(0.0, c / 3), (-sign * v, outside)]
    # C/D = sign*(-v+A*y+B*y^2), y=(x-t)/(1-t)
    A = (1 - c) ** 2 * (s - x) / (1 - x)
    B = (1 - c) ** 2 * (0.5 - (s - x) / (1 - x))
    lim = (x - c) / (1 - c)

    def area(a, b):
        return ((1 - a) ** 3 - (1 - b) ** 3) / (3 * (1 - c) ** 2)

    def integral(a, b):
        return sign * (
            (s - x) * ((x - a) ** 2 - (x - b) ** 2) / 2
            + ((x - a) ** 3 - (x - b) ** 3) / 6
            - v * area(a, b)
        )

    def positive(lam):
        # Separate each interval of the central quadratic.
        aa, bb, cc = sign * B, sign * A, -sign * v - lam
        D = bb * bb - 4 * aa * cc
        ys = [0.0, lim]
        if aa == 0.0:
            if bb:
                ys.append(-cc / bb)
        elif D >= 0:
            h = -0.5 * (bb + np.copysign(np.sqrt(D), bb))
            if h:
                ys.extend([h / aa, cc / h])
        pts = sorted(set([c, x] + [(x - y) / (1 - y) for y in ys if 0 < y < lim]))
        intervals = []
        for a, b in zip(pts, pts[1:]):
            m = (a + b) / 2
            z = (x - m) / (1 - m)
            if aa * z * z + bb * z + cc > 0:
                intervals.append((a, b))
        return intervals

    def fill(lam):
        return sum(w for val, w in nodes if val > lam) + sum(
            area(a, b) for a, b in positive(lam)
        )

    lam = None
    for val, _ in nodes:
        g = fill(val)
        if g - 1e-13 <= required <= g + sum(w for v0, w in nodes if v0 == val) + 1e-13:
            lam = val
            break
    if lam is None:
        C = abs(A) + abs(B) + abs(v) + 0.01
        if required <= 1e-14:
            lam = C
        elif required >= 1 / 3 - 1e-14:
            lam = -C
        else:
            lam = brentq(lambda q: fill(q) - required, -C, C, xtol=5.0e-16)
    total = integral(c, x) + nodes[1][0] * outside
    reward = sum(max(0, val - lam) * w for val, w in nodes) + sum(
        integral(a, b) - lam * area(a, b) for a, b in positive(lam)
    )
    value = sign * v * hi + L * (2 * (reward + lam * required) - total)
    if detail:
        return value, positive(lam), lam
    return value


def sharp(r, x, L, s):
    if x == r.x:
        return (0.0, 0.0)
    lo, hi = means(r)
    if x > r.x:
        z = (r.x, x, lo, hi, L, s)
    else:
        z = (1 - r.x, 1 - x, hi, lo, L, 1 - s)
    return -envelope(*z, -1), envelope(*z, 1)


def check():
    rng = np.random.default_rng(7932)
    rows = []
    for i in FEEDS:
        r = contact(i)
        a, b = means(r)
        w, slope = cubic(r)
        L = 3 * abs(a - b)
        assert abs(L - 6 * abs(slope)) < 1e-10
        for _ in range(10):
            x = rng.uniform(0.005, 0.995)
            s = rng.choice([0.0, 1.0, rng.random()])

            def fx(t):
                return t * (1 - t) * (w + slope * t) + (s - t) * (
                    (1 - 2 * t) * (w + slope * t) + slope * t * (1 - t)
                )

            val = fx(x) - fx(r.x)
            e = sharp(r, x, L, s)
            assert max(abs(v - val) for v in e) < 1e-10
            # Midpoint discretization of derivative integral, sorted fractional knapsack.
            h = 1.5 * L + 0.3
            if x < r.x:
                j = 1 - r.x
                z = 1 - x
                ss = 1 - s
                aa = b
                bb = a
            else:
                j = r.x
                z = x
                ss = s
                aa = a
                bb = b
            d = np.linspace(0.0, 1.0, 4001)
            t = (d[1:] + d[:-1]) / 2
            y = (z - j) * (ss - (z + j) / 2)
            D = np.where(t < j, (t / j) ** 2, ((1 - t) / (1 - j)) ** 2)
            C = np.where(t < j, 0, np.maximum(0, z - t) * (ss - (z + t) / 2) - y * D)
            for sign in (-1, 1):
                res0 = envelope(j, z, aa, bb, h, ss, sign)
                idx = np.argsort(-sign * C / D)
                p = np.cumsum(D[idx]) / len(t)
                q = np.cumsum(sign * C[idx]) / len(t)
                gain = np.interp((p[-1] + (bb - aa) / h) / 2, np.r_[0, p], np.r_[0, q])
                res = sign * y * bb + h * (2 * gain - q[-1])
                rows.append(
                    dict(
                        i=i,
                        x=x,
                        s=s,
                        sign=sign,
                        analytic=res0,
                        quadrature=res,
                        err=abs(res - res0),
                    )
                )
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "envelope_checks.csv", index=False)
    print(f.nlargest(4, "err").round(8).to_string(index=False))
    assert f.err.max() < 1e-5


if __name__ == "__main__":
    check()
