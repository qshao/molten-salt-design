"""Transfer calculation for an infinite array of connected s by s cells with local loops."""

from itertools import product
from collections import defaultdict
from functools import lru_cache
import numpy as np
from network_groups import R, LI_K, values
from compare import records, save, OP, DIRECT, TB, DATA, errors
from checks import square_groups, exact
from liquid import Pair
from sharing import fraction, fusion


@lru_cache(None)
def counts(s, width):
    """Open the diagonal corner spins in the first width rows and columns.

    Retain outgoing signs in row factors and incoming signs in column factors.
    Count field per shared variable in the row, exactly once.
    """
    if not 1 <= width < s <= 5:
        raise ValueError("Require 1 <= width < s <= 5")
    parts = {(0, (0,) * s, 0): 1}
    for i in range(s):
        nxt = defaultdict(int)
        for (out, cols, p), count in parts.items():
            for row in product((0, 1), repeat=s):
                a = 2 * sum(row) - s
                new = [cols[k] + row[k] for k in range(s)]
                label = out
                if i < width:
                    new[i] -= row[i]
                    label += row[i] << i
                new[width:] = sorted(new[width:])
                nxt[label, tuple(new), p + (a * a - s) // 2] += count
        parts = nxt
    totals = defaultdict(int)
    for (out, cols, p), count in parts.items():
        m = 2 * (sum(cols) + out.bit_count()) - s * s
        for inc in range(2**width):
            total = p + sum(
                ((2 * (n + ((inc >> i) & 1)) - s) ** 2 - s) // 2 for i, n in enumerate(cols)
            )
            totals[inc, out, m, total] += count
    hist = defaultdict(int)
    for (i, j, m, p), n in totals.items():
        if i == j:
            hist[m, p] += n
    m, p, n = square_groups(s)
    assert hist == dict(zip(zip(m, p), n))
    assert sum(totals.values()) == 2 ** (s * s + width)
    return np.array([[*key, n] for key, n in totals.items()], dtype=np.int64).T


def matrix(s, width, t, h, j):
    inc, out, m, p, count = counts(s, width)
    a = h * m + j * p / (2 * (s - 1))
    # Split the field on open variables equally so the transfer matrix is symmetric.
    bits = np.array([i.bit_count() for i in range(2**width)])
    a += h * (bits[inc] - bits[out])
    wt = np.exp(a / t) * count / 2 ** (s * s)
    dim = 2**width

    def aggregate(w):
        return np.bincount(inc * dim + out, weights=w, minlength=dim * dim).reshape(dim, dim)

    return tuple(aggregate(wt * a**k) for k in (0, 1, 2))


def chain(s, width, t, params):
    """Analytic first and second inverse-temperature derivatives of the Perron root."""
    u, h, j = params
    q, dq, ddq = matrix(s, width, t, h, j)
    eig, vec = np.linalg.eigh(q)
    root = eig[-1]
    v = vec[:, -1]
    derivative = vec.T @ dq @ v
    b = derivative[-1] / root
    c = (v @ ddq @ v + 2 * np.sum(derivative[:-1] ** 2 / (root - eig[:-1]))) / root - b * b
    g0, h0, c0 = Pair(0.0, modes=LI_K.modes).values(t)
    return np.array(
        [u + g0 - R * t * np.log(root) / s**2, u + h0 - R * b / s**2, c0 + R * c / (t * s) ** 2]
    )


def metrics(fn):
    from scipy.optimize import brentq

    t = np.r_[TB, 884.0, 1083.0, 1176.0, 1360.0, DIRECT]
    g, h, c = np.array([fn(tt) for tt in t]).T
    x, _, z, _ = DATA["liquidus"]

    def point(x):
        rho, dx, _ = fraction(x)

        def residual(t):
            f = fn(t)[0]
            a, b = fusion(t)
            return max(
                a + f * (rho + (1 - x) * dx) + R * t * np.log(x),
                b + f * (rho - x * dx) + R * t * np.log(1 - x),
            )

        return brentq(residual, 732.9, 1360)

    temps = np.array([point(xi) for xi in x])
    results = [
        g[0],
        (h[2] - h[1]) / 199,
        68.074 + OP @ h[5:],
        (h[4] - h[3]) / 184,
        *errors(temps, z),
    ]
    for key in ("H1121", "H1176", "H1360"):
        x, t, z, b = DATA[key]
        pred = fraction(x)[0] * fn(t[0])[1]
        results.extend(errors(pred, z))
    return results


def run():
    rows = []
    for tag in ("mean", "graph8"):
        ids, table = records(tag)
        p = tuple(float(a[ids.index((10, 10)), 0]) for a in table)
        for s in (4, 5):
            for width in range(s + 1):
                if width == s:

                    def fn(t):
                        return values((s, s), t, p)[:3]

                    label = "tree"
                elif width == 0:

                    def fn(t):
                        return np.array(exact(s, t, p)).reshape(3)

                    label = "isolated"
                else:

                    def fn(t):
                        return chain(s, width, t, p)

                    label = "chain" + str(width)
                rows.append([tag, s, label, *metrics(fn)])
                print(tag, s, label, *(round(float(x), 3) for x in rows[-1][3:9]))
    save(
        "loops",
        "source size wiring G_anchor cool direct hot phase_rms phase_max rms1121 max1121 rms1176 max1176 rms1360 max1360",
        rows,
    )


if __name__ == "__main__":
    run()
