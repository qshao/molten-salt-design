"""How much heat curvature do the reported drop means force at a chosen width?
No choice of offset, slope or kinetic parameters.
"""

from itertools import combinations
import numpy as np
from base28 import save
from caloric import dataset, baseline
from drop_heat import points
from junctions28 import candidate


def check(t, h, b, w):
    i, j = np.triu_indices(len(t), 1)
    d = (h[j] - h[i]) / (t[j] - t[i])
    s = (b[j] + b[i]) / (t[j] - t[i])
    lower = d - w * s
    r = d + w * s
    a, u = lower.argmax(), r.argmin()
    # Threshold over pairs of slopes of a common line. Equivalent to all
    # three-point interpolation contrasts at the same set of widths.
    req = (d[:, None] - d) / (s[:, None] + s)
    k, g, v = np.array(list(combinations(range(len(t)), 3))).T
    p = (t[v] - t[g]) / (t[v] - t[k])
    delta = h[g] - p * h[k] - (1 - p) * h[v]
    bound = b[g] + p * b[k] + (1 - p) * b[v]
    vals = 2 * np.maximum(0, abs(delta) - w * bound) / ((t[v] - t[g]) * (t[g] - t[k]))
    z = vals.argmax()
    assert abs(np.max(abs(delta) / bound) - req.max()) < 1.0e-9
    return [
        t[i[a]],
        t[j[a]],
        lower[a],
        t[i[u]],
        t[j[u]],
        r[u],
        np.max(-d / s),
        req.max(),
        vals[z],
        *[t[vv[z]] if vals[z] > 0 else "" for vv in (k, g, v)],
        delta[z] if vals[z] > 0 else "",
        bound[z] if vals[z] > 0 else "",
    ]


def main():
    rows = []
    cur = []
    for j in (2, 3, 4):
        for x, *_ in dataset(j):
            t, h, b, n = points(j, x)
            for tag, scale in [("scatter", b), ("sem", b / np.sqrt(n))]:
                for w in [1.0, 1.1, 1.15, 1.2, 1.25, 1.5, 2.0]:
                    rows.append([j, x, tag, w, *check(t, h, scale, w)])
            if j == 2:
                continue
            v = np.linspace(t.min(), t.max(), 2001)
            for law in ("legacy", "vector", "root", "budget"):
                c = candidate(j, law).excess(np.array(x))(v)[2]
                cur.append(
                    [
                        j,
                        x,
                        law,
                        baseline(j, x),
                        baseline(j, x, "D"),
                        min(c),
                        max(c),
                        max(abs(np.gradient(c, v))),
                    ]
                )
    save(
        "chords28",
        "j xLi type width Ta Tb min_slope Tc Td max_slope increasing_floor line_floor min_sup_dCp T1 T2 T3 Q bound",
        rows,
    )
    save("secant_shapes", "j xLi law pure pure_D min_c max_c derivative_grid", cur)


if __name__ == "__main__":
    main()
