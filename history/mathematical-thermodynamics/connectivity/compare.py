"""Propagate the two existing parameter tables without adjusting any coefficients."""

import csv
import numpy as np
from network_groups import HERE, R, values, NETWORKS
from sharing import observations, fraction, thermal, fusion, PRIOR

TB = 764.9768217410509
DIRECT = np.array([884.5, 909.2, 934.1, 959.0, 983.9, 1008.8, 1033.6, 1058.5, 1083.2])
WT = (
    np.array([1755.62, 3272.61, 3257.18, 4320.06, 4438.66, 3770.73, 6002.85, 4353.86, 2463.05])
    ** -2
)
DELTA = DIRECT - np.average(DIRECT, weights=WT)
OP = WT * DELTA / (WT @ DELTA**2)
DATA = observations()


def save(name, fields, rows):
    file = HERE / "results" / (name + ".csv")
    file.parent.mkdir(exist_ok=True)
    with file.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(fields.split())
        for row in rows:
            assert len(row) == len(fields.split())
            writer.writerow(row)


def evaluate(name, t, p):
    t = np.asarray(t, dtype=float)
    if name == "mean":
        g, h, c, _, _, d = thermal(t, 1.0, "contact", p)
        return g, h, c, d
    g, h, c, _, gap, _ = values(NETWORKS[name], t, p)
    return g, h, c, gap


def records(tag):
    with (PRIOR / "results/stress.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["name"] == tag and int(r["roots"]) == 1]
    idx = [(int(r["i"]), int(r["j"])) for r in rows]
    zero, h, j, shift = np.array(
        [[0.0, float(r["h"]), float(r["J"]), float(r["shift"])] for r in rows]
    ).T[:, :, None]
    ref = "mean" if tag == "mean" else "edges"
    u = -18670.5 / 4 + shift - evaluate(ref, 1176.0, (zero, h, j))[1]
    return idx, (u, h, j)


def phase(name, p, x):
    """Newton solve each pure-solid branch using d(G/T)/dT = -H/T^2."""
    v, q, _ = fraction(x)
    factors = (v + (1 - x) * q, v - x * q)
    # For measured compositions the solid with larger driving force can switch.
    t = np.broadcast_to(1100 - 300 * (4 * x * (1 - x)), (len(p[0]), len(x))).copy()

    def step(t):
        g, h, *_ = evaluate(name, t, p)
        gl, gk = fusion(t)
        hl = 14518 - 0.008709 * t * t + 21.494 * t - 530000 / t
        hk = 13763 - 0.007211 * t * t + 20.962 * t
        a, b = factors
        li = gl + g * a + R * t * np.log(x)
        k = gk + g * b + R * t * np.log(1 - x)
        return np.maximum(li, k), np.where(li > k, hl + h * a, hk + h * b)

    for _ in range(12):
        r, den = step(t)
        if np.max(abs(r)) < 1e-7:
            if not np.all((t >= 732.9) & (t <= 1360.0)):
                raise ValueError("Out-of-domain root")
            return t
        if np.any(den <= 0):
            raise ArithmeticError("Nonpositive active enthalpy")
        t = np.clip(t + t * r / den, 732.9, 1360.0)
    raise ArithmeticError("Unresolved liquidus")


def errors(pred, obs):
    r = pred - obs
    return np.sqrt(np.mean(r * r, axis=-1)), np.max(abs(r), axis=-1)


def score(name, p):
    t = np.r_[TB, 884.0, 1083.0, 1121.0, 1176.0, 1360.0, DIRECT]
    g, h, c, gap = evaluate(name, t, p)
    cool = (h[:, 2] - h[:, 1]) / 199.0
    hot = (h[:, 5] - h[:, 4]) / 184.0
    direct = 68.074 + h[:, 6:] @ OP
    x, _, z, _ = DATA["liquidus"]
    temp = phase(name, p, x)
    data = [g[:, 0], cool, direct, hot, *errors(temp, z)]
    for i, key in enumerate(("H1121", "H1176", "H1360")):
        x, _, z, b = DATA[key]
        pred = h[:, 3 + i, None] * fraction(x)[0]
        data.extend((*errors(pred, z), np.sum(abs(pred - z) <= b, axis=1)))
    return np.array(data).T


FIELDS = "G_anchor cool direct hot phase_rms phase_max rms1121 max1121 in1121 rms1176 max1176 in1176 rms1360 max1360 in1360"


def run():
    grid = []
    central = []
    summary = []
    curves = []
    for tag in ("mean", "graph8"):
        idx, p = records(tag)
        center = idx.index((10, 10))
        base = "mean" if tag == "mean" else "edges"
        baseline = score(base, p)
        for name in ("mean", *NETWORKS):
            r = score(name, p) if name != base else baseline
            for (i, j), row in zip(idx, r):
                grid.append([tag, name, i, j, *row])
            pooled = abs(r[:, 1] - 7.6575) <= 1.0775
            direct = abs(r[:, 2] - 77.08685043665422) <= 5.757595451733615
            hot = abs(r[:, 3] - 3.3483713240467154) <= 1.31
            wins = lambda col: sum(np.all(r[:, col : col + 2] < baseline[:, col : col + 2], axis=1))
            summary.append(
                [
                    tag,
                    name,
                    len(idx),
                    sum(pooled),
                    sum(direct),
                    sum(hot),
                    sum(pooled & direct & hot),
                    wins(4),
                    wins(6),
                    wins(9),
                    wins(12),
                    r[:, 4].min(),
                    r[:, 4].max(),
                    r[:, 5].min(),
                    r[:, 5].max(),
                ]
            )
            t = np.linspace(732.9, 1360.0, 501)
            g, h, c, gap = evaluate(name, t, tuple(float(v[center, 0]) for v in p))
            if name == "mean":
                from sharing import spin

                m = spin(t, float(p[1][center, 0]), float(p[2][center, 0]))[0]
                corr = m * m
            else:
                *_, m, _, corr = values(NETWORKS[name], t, tuple(float(v[center, 0]) for v in p))
            curves.extend([tag, name, *row] for row in zip(t, g, h, c, gap, m, corr))
            peaks = np.count_nonzero(np.diff(np.sign(np.diff(c))) < 0)
            central.append(
                [tag, name, *r[center], min(c), max(c), t[c.argmax()], peaks, min(gap), max(g)]
            )
            print(
                tag, name, *(round(float(z), 3) for z in r[center, :8]), summary[-1][6], flush=True
            )
    save(
        "central", "source network " + FIELDS + " min_cp max_cp peak_T peaks min_gap max_G", central
    )
    save(
        "sensitivity",
        "source network n pooled direct hot all_heat wins_phase wins1121 wins1176 wins1360 min_rms max_rms min_worst max_worst",
        summary,
    )
    save("scenarios", "source network i j " + FIELDS, grid)
    save("curves", "source network T G H Cp margin m product", curves)


if __name__ == "__main__":
    run()
