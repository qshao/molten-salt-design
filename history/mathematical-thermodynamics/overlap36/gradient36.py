"""Necessary curvature for two nearby assignments to share a liquidus."""

import numpy as np
from multi36 import pixels
from volume36 import shift, base, tangent
from fourth36 import PARENTS
from arrests36 import upper, TESTS, DATA
from ladder35 import save, R
from events36 import solids


def examples():
    # Compose A (lower T) and B (higher T) with a reading rectangle for the drawing.
    def find(p, c, target):
        v = [
            q
            for q in pixels()
            if q[0] == p and q[2] == c and q[3] == "upper" and abs(q[7] - target) < 0.1
        ]
        (row,) = v
        return np.reshape(row[10:], (3, 3)), row[7:10]

    d = DATA[15]
    x, t = find("10a", "printed", 947.67)
    assert np.allclose(x[0], DATA[751].x) and abs(t[0] - DATA[751].t) < 1e-6
    yield "10a", "NKC", np.array(d.x), d.t, x, t, 1
    x, t = find("6b", "S5", 985.11)
    yield "6b", "LNC", np.array([0.21, 0.40, 0.39]), 1037.3, x, t, -1


def bound(lo_a, hi_a, lo_b, hi_b):
    # Every admissible straight segment is covered, including endpoint uncertainty.
    xmin = np.minimum(lo_a, lo_b)
    xmax = np.maximum(hi_a, hi_b)
    step_hi = hi_b - lo_a
    size = np.maximum(abs(step_hi), abs(lo_b - hi_a))
    v = np.sqrt(sum(size**2 / xmin))
    inner = np.maximum(step_hi / xmin, step_hi / xmax)
    # PSD operator with spectrum in [0,M] improves Cauchy by centering at M/2.
    return 0.5 * (v * np.sqrt(1 / xmin - 1) + inner)


def main():
    out = []
    scores = []
    for panel, s, table, t, xs, ts, direction in examples():
        x = xs[0]
        y = ts[0]
        a, b = (table, x) if direction > 0 else (x, table)
        low = min(t, y) + 10
        high = max(t, y) - 10
        for rect in (0, 2):
            for dx in (0.0, 0.005, 0.01):
                xl, xh = (xs.min(0), xs.max(0)) if rect else (x, x)
                delta = (ts[1] if direction > 0 else ts[2]) if rect else y
                gap = direction * (delta - t) - 20
                left = [table - dx, table + dx]
                right = [xl, xh]
                c = bound(*(left + right if direction > 0 else right + left))
                denom = R * (max(t, ts[2] if rect else y) - 10) * c.max()
                for slope in (5.0, 10.0, 15.0, 20.0, 25.0):
                    out.append(
                        [
                            panel,
                            s,
                            rect,
                            dx,
                            gap,
                            slope,
                            *c,
                            s[c.argmax()],
                            gap * slope / denom,
                        ]
                    )
        for name, model in PARENTS.items():
            law = TESTS[name]

            def dr(t):
                return {
                    k: d for k, (d, _) in solids(s, "F", law(s, "F", a, t), t).items()
                }

            u, v = dr(low), dr(high)
            slopes = {key: (u[key] - v[key]) / (high - low) for key in u}
            k = min(slopes, key=slopes.get)
            eig = []
            for w in np.linspace(0, 1, 101):
                z = a * (1 - w) + b * w
                D = tangent(z)
                eig.extend(
                    1
                    + np.linalg.eigvalsh(
                        D.T @ (base(s, "F", z, high) + shift(model, s, "F", z)[2]) @ D
                    )
                )
            e, f = upper(law, s, "F", a)
            g, h = upper(law, s, "F", b)
            scores.append(
                [
                    panel,
                    s,
                    name,
                    low,
                    high,
                    e,
                    f,
                    g,
                    h,
                    g - e,
                    k,
                    slopes[k],
                    min(eig),
                    max(eig),
                    slopes[k] * (high - low) / (R * high * bound(a, a, b, b).max()),
                ]
            )
    save(
        "gradient_limits",
        "panel s pixels table_half gap entropy c1 c2 c3 max_phase necessary",
        out,
    )
    save(
        "gradient_laws",
        "panel s law low high A phaseA B phaseB gap slowest entropy minimum maximum necessary",
        scores,
    )


if __name__ == "__main__":
    main()
