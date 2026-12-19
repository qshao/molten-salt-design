"""One-link cell chain. Scalar transfer formulas for a batch of inherited parameter sets."""

import numpy as np
from loops import counts
from compare import records, DATA, save, errors, OP, DIRECT, TB, evaluate
from network_groups import R, LI_K
from sharing import fraction, fusion


def one(t, p):
    """Perron root and its inverse-temperature derivative from a symmetric 2x2 matrix."""
    t = np.asarray(t)
    u, h, j = p
    beta, field, coupling = np.broadcast_arrays(1 / t, h, j)
    shape = beta.shape
    beta = beta.reshape(-1, 1)
    field = field.reshape(-1, 1)
    coupling = coupling.reshape(-1, 1)
    i, o, m, q, count = counts(5, 1)

    def entry(a, b):
        keep = (i == a) & (o == b)
        z = field * (m[keep] + a - b) + coupling * q[keep] / 8
        wt = np.exp(beta * z) * count[keep] / 2**25
        return wt.sum(axis=1).reshape(shape), (wt * z).sum(axis=1).reshape(shape)

    a, da = entry(0, 0)
    b, db = entry(0, 1)
    c, dc = entry(1, 1)
    rad = np.sqrt((a - c) ** 2 + 4 * b * b)
    root = (a + c + rad) / 2
    der = (da + dc + ((a - c) * (da - dc) + 4 * b * db) / rad) / 2
    g = u - R * t * np.log(root) / 25
    ent = u - R * der / (25 * root)
    for mix, ref in LI_K.modes:
        for theta, sign in ((mix, 1), (ref, -1)):
            y = theta / t
            g = g + sign * R * t * np.log(-np.expm1(-y))
            ent = ent + sign * R * theta / np.expm1(y)
    return g, ent


def phase(p):
    x, _, z, _ = DATA["liquidus"]
    v, q, _ = fraction(x)
    a, b = v + (1 - x) * q, v - x * q
    t = np.broadcast_to(1100 - 1200 * x * (1 - x), (len(p[0]), len(x))).copy()
    for _ in range(12):
        g, h = one(t, p)
        gl, gk = fusion(t)
        li = gl + g * a + R * t * np.log(x)
        k = gk + g * b + R * t * np.log(1 - x)
        hl = 14518 - 0.008709 * t * t + 21.494 * t - 530000 / t
        hk = 13763 - 0.007211 * t * t + 20.962 * t
        r = np.maximum(li, k)
        if np.max(abs(r)) < 1.0e-7:
            assert np.all((t >= 732.9) & (t <= 1360))
            return errors(t, z)
        t = t + t * r / np.where(li > k, hl + h * a, hk + h * b)
    raise ArithmeticError("Unresolved phase root")


def run():
    rows = []
    summary = []
    for source in ("mean", "graph8"):
        idx, p = records(source)
        for name in ("mean" if source == "mean" else "edges", "quintets", "chain1"):
            t = np.r_[TB, 884.0, 1083.0, 1121.0, 1176.0, 1360.0, DIRECT]
            if name == "chain1":
                g, h = one(t, p)
                phase_scores = phase(p)
            else:
                g, h, *_ = evaluate(name, t, p)
                from compare import phase as branching

                x, _, z, _ = DATA["liquidus"]
                phase_scores = errors(branching(name, p, x), z)
            g0 = g[:, 0]
            cool = (h[:, 2] - h[:, 1]) / 199
            direct = 68.074 + h[:, 6:] @ OP
            hot = (h[:, 5] - h[:, 4]) / 184
            p1 = h[:, 4]
            p2 = h[:, 5]
            # Same two digitized levels and their actual bars as in the source ledger.
            low = abs(p1 + 4650.49) <= 136.13
            high = abs(p2 + 4034.39) <= 198.99
            thermal = (abs(cool - 7.6575) <= 1.0775) & (abs(direct - 77.08685044) <= 5.75759545)
            joint = thermal & low & high
            slopes = thermal & (abs(hot - 3.3483713) <= 1.31)
            score = [g0, cool, direct, hot, p1, p2, *phase_scores]
            for l, key in enumerate(("H1121", "H1176", "H1360")):
                x, _, z, _ = DATA[key]
                score.extend(errors(fraction(x)[0] * h[:, 3 + l, None], z))
            for (i, j), row in zip(idx, np.array(score).T):
                rows.append([source, name, i, j, *row])
            summary.append(
                [
                    source,
                    name,
                    len(idx),
                    sum(thermal),
                    sum(slopes),
                    sum(low),
                    sum(high),
                    sum(low & high),
                    sum(joint),
                    *(a[idx.index((10, 10))] for a in score),
                ]
            )
    fields = "G_anchor cool direct hot H1176 H1360 phase_rms phase_max rms1121 max1121 rms1176 max1176 rms1360 max1360"
    save("loop_grid", "source network i j " + fields, rows)
    save(
        "loop_summary",
        "source network n both_cool slopes at1176 at1360 both_levels joint " + fields,
        summary,
    )
    for row in summary:
        print(*row[:9], *[round(x, 2) for x in row[9:15]])


if __name__ == "__main__":
    run()
