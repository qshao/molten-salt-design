"""Controls with matched reference degrees and a finite graph containing longer loops."""

from collections import defaultdict
from functools import lru_cache
from itertools import product
import csv
import numpy as np
from scipy.special import logsumexp
from compare import records, save, score, FIELDS, PRIOR, TB, OP, DIRECT
from network_groups import NETWORKS, values, R, LI_K
from liquid import Pair


@lru_cache(None)
def square_groups(s):
    """s by s sites. One group on every row and column. Keep sorted column counts."""
    if not 2 <= s <= 6:
        raise ValueError("Exact count supports group sizes 2 through 6")
    partial = {((0,) * s, 0): 1}
    for _ in range(s):
        nxt = defaultdict(int)
        for (counts, pairs), count in partial.items():
            for row in product((0, 1), repeat=s):
                m = 2 * sum(row) - s
                new = tuple(sorted(a + b for a, b in zip(counts, row)))
                nxt[new, pairs + (m * m - s) // 2] += count
        partial = nxt
    totals = defaultdict(int)
    for (counts, pairs), count in partial.items():
        m = 2 * sum(counts) - s * s
        p = pairs + sum(((2 * k - s) ** 2 - s) // 2 for k in counts)
        totals[m, p] += count
    assert sum(totals.values()) == 2 ** (s * s)
    assert all(totals[-m, p] == v for (m, p), v in totals.items())
    return np.array([[m, p, count] for (m, p), count in sorted(totals.items())], dtype=np.int64).T


def exact(s, t, params):
    u, h, j = params
    n = s * s
    z = 2 * (s - 1)
    m, p, count = square_groups(s)
    q = h * m + (j / z) * p
    weight = q / np.asarray(t)[..., None] + np.log(count) - n * np.log(2.0)
    phi = logsumexp(weight, axis=-1)
    prob = np.exp(weight - phi[..., None])
    mean = prob @ q
    var = np.sum(prob * (q - mean[..., None]) ** 2, axis=-1)
    modes = Pair(0.0, modes=LI_K.modes)
    g0, h0, cp0 = np.array([modes.values(x) for x in np.atleast_1d(t)]).T
    return u + g0 - R * t * phi / n, u + h0 - R * mean / n, cp0 + R * var / (n * t * t)


def matched():
    with (PRIOR / "results/graphs.csv").open() as f:
        data = [
            r
            for r in csv.DictReader(f)
            if r["n"] == "2" and float(r["m"]) == 1 and int(r["count"]) == 1
        ]
    rows = []
    for r in data:
        z = int(r["z"])
        if z not in (6, 8, 12, 24):
            continue
        p = tuple(np.array([[float(r[a])]]) for a in ("static", "h", "J"))
        for s in (2, 3, 4, 5, 7):
            if z % (s - 1):
                continue
            sizes = (s,) * (z // (s - 1))
            NETWORKS["control"] = sizes
            try:
                result = score("control", p)[0]
            finally:
                del NETWORKS["control"]
            if s == 2:
                np.testing.assert_allclose(
                    result[[1, 2, 4, 5]],
                    [float(r[a]) for a in ("pooled", "direct", "phase_rms", "phase_max")],
                    atol=1e-6,
                )
            rows.append([z, s, len(sizes), *(a.item() for a in p), *result])
    save("matched", "z size groups U h J " + FIELDS, rows)


def finite():
    rows = []
    t = np.r_[TB, 884.0, 1083.0, 1176.0, 1360.0, DIRECT]
    for tag in ("mean", "graph8"):
        ids, table = records(tag)
        p = tuple(float(a[ids.index((10, 10)), 0]) for a in table)
        for s in (3, 4, 5):
            for kind in ("tree", "square"):
                g, h, c = exact(s, t, p) if kind == "square" else values((s, s), t, p)[:3]
                rows.append(
                    [
                        tag,
                        s,
                        2 * (s - 1),
                        kind,
                        g[0],
                        (h[2] - h[1]) / 199,
                        68.074 + OP @ h[5:],
                        (h[4] - h[3]) / 184,
                        h[3],
                        h[4],
                    ]
                )
    save("finite", "source size z graph G_anchor cool direct hot H1176 H1360", rows)


if __name__ == "__main__":
    matched()
    finite()
