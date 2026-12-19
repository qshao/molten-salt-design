"""Resolve melting sequences on the full binary interval and separate contact tests."""

from itertools import product
import os
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize_scalar
from ladder35 import save, ANIONS
from solids36 import point, liquid, phase, raw, metrics
from experiment36 import SAMPLES, PAIRS
from sensitivity36 import SOFT_LAWS, W

MODELS = {
    "S": SOFT_LAWS[0],
    "J": SOFT_LAWS[1],
    "W": W,
    "SP": "SP",
    "35": "35",
    "ideal": "ideal",
}
MESH = 1000
CHECK = 4  # every fourth interior composition for independent root scans


def liquidus(s, a, u, law, mode="mixed"):
    if u == 0 or u == 1:
        from scipy.optimize import brentq

        c = s[0] if u else s[1]
        return brentq(lambda t: raw(c, a, t).item(), 700.0, 1400.0), c, 1.0
    return point(s, a, np.array([u, 1 - u]), law, mode=mode)


def project(s, name, y):
    """Fraction of the first component in the solid."""
    if len(name) == 1:
        return float(name == s[0])
    if name == "LC_line":
        return y
    if "+" in name:
        return y if name.split("+")[1] == s[0] else 1 - y
    return np.nan


def detail(s, a, u, law):
    t, name, y = liquidus(s, a, u, law)
    if u in (0, 1):
        return [t, name, project(s, name, y), np.nan, np.nan]
    x = np.array([u, 1 - u])

    def drive(t):
        return phase(s, a, t, liquid(law, s, a, x, t))[0]

    # Minus the T derivative of the maximum driving force. Differences
    # may span a corner at a switch, so report the two sides.
    dt = 0.002
    values = [drive(t + i * dt) for i in (-1, 0, 1)]
    return [t, name, project(s, name, y), *((-np.diff(values) / dt).tolist())]


def scans(s, a, u, law):
    x = np.array([u, 1 - u])

    def drive(t):
        return phase(s, a, t, liquid(law, s, a, x, t))[0]

    t = np.arange(400.0, 1551.0, 25.0)
    q = np.array([drive(ti) for ti in t])
    return [int(q[0] < 0), int(q[-1] > 0), int(np.sum(np.diff(q > 0)))]


def turns(s, a, law, xx, temp):
    # Extremize the liquidus in each neighboring cell pair. Distinguish a
    # cusp (with a change in coexisting phases) from a smooth turn.
    slope = np.diff(temp)
    rows = []
    for i in np.flatnonzero(slope[1:] * slope[:-1] < 0) + 1:
        sign = 1 if slope[i] > 0 else -1
        where = minimize_scalar(
            lambda u: sign * liquidus(s, a, u, law)[0],
            bounds=(xx[i - 1], xx[i + 1]),
            method="bounded",
            options={"xatol": 1.0e-12},
        )
        u = where.x
        t = where.fun * sign
        info = []
        for eps in (-2e-6, 2e-6):
            v, name, y = liquidus(s, a, u + eps, law)
            info += [name, project(s, name, y), (v - t) / eps]
        rows.append(["min" if sign == 1 else "max", u, t, *info])
    return rows


def trace(task):
    tag, s, a = task
    law = MODELS[tag]
    xx = np.linspace(0, 1, MESH + 1)
    values = []
    changes = []
    prev = last = None
    for i, u in enumerate(xx):
        t, name, y, low, high = detail(s, a, u, law)
        checks = (
            scans(s, a, u, law)
            if (0 < i < MESH and i % CHECK == CHECK // 2)
            else [""] * 3
        )
        values.append([tag, s, a, u, t, name, y, low, high, *checks])
        if 1 < i < MESH and (prev != name or abs(y - last) > 0.15):
            # Locate the jump either in active solid or in its composition.
            left, r = xx[i - 1], u
            for j in range(30):
                m = (left + r) / 2
                tm, who, f = liquidus(s, a, m, law)
                if who == prev and abs(project(s, who, f) - last) < 0.15:
                    left = m
                else:
                    r = m
            v = (left + r) / 2
            tv = liquidus(s, a, v, law)[0]
            angles = []
            for eps in (-2.0e-6, 2.0e-6):
                te, who, f = liquidus(s, a, v + eps, law)
                angles += [who, project(s, who, f), (te - tv) / eps]
            changes.append([tag, s, a, v, tv, *angles])
        prev, last = name, y
    temp = np.array([v[4] for v in values])
    extreme = turns(s, a, law, xx, temp)
    dtdx = np.diff(temp)
    # Verify predicted sign of derivative on intervals whose endpoints
    # have the same sign of y-x and no change in solid identity.
    bad = 0
    tested = 0
    for i in range(1, MESH - 1):
        left, r = values[i : i + 2]
        if left[5] != r[5] or (left[6] - left[3]) * (r[6] - r[3]) <= 0:
            continue
        tested += 1
        bad += int((left[6] - left[3]) * dtdx[i] < -1.0e-12)
    lower = min(min(v[7:9]) for v in values[1:-1])
    warnings = sum(v[-3:] != [0, 0, 1] for v in values if v[-1] != "")
    boundary = (
        list(min(extreme, key=lambda r: r[2])) if extreme else ["", np.nan, np.nan]
    )
    ref = next(q for q in SAMPLES[:12] if q.id == s + a)
    pred = liquidus(s, a, ref.x[0], law)
    row = [
        tag,
        s,
        a,
        *boundary[1:3],
        ref.x[0],
        ref.target,
        pred[0],
        boundary[1] - ref.x[0],
        boundary[2] - ref.target,
        pred[0] - ref.target,
        len(extreme),
        len(changes),
        lower,
        tested,
        bad,
        sum(v[-1] != "" for v in values),
        warnings,
    ]
    return row, values, changes, [[tag, s, a, *r] for r in extreme]


def main():
    tasks = list(product(MODELS, PAIRS, ANIONS))
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        data = list(pool.imap(trace, tasks, chunksize=1))
    fields = "model system anion "
    sides = "x T left yleft slopeleft right yright sloperight"
    save(
        "shape",
        fields
        + "xmin Tmin xref Tref Tfixed dx dmin dfixed turns switches min_delta_s segments wrong_sign scans warnings",
        [row for row, *_ in data],
    )
    save(
        "shape_grid",
        fields + "x T solid y low_s high_s bad_low bad_high crossings",
        [u for _, values, *_ in data for u in values],
    )
    save(
        "shape_switch",
        fields + sides,
        [r for _, _, changes, _ in data for r in changes],
    )
    save(
        "shape_turn",
        fields + "type " + sides,
        [r for *_, extreme in data for r in extreme],
    )
    summary = []
    for tag in MODELS:
        block = [r for r, *_ in data if r[0] == tag]
        summary.append(
            [
                tag,
                *metrics([r[8] for r in block]),
                *metrics([r[9] for r in block]),
                *metrics([r[10] for r in block]),
                min(r[13] for r in block),
                *np.sum([r[14:] for r in block], axis=0),
            ]
        )
    save(
        "shape_summary",
        "model dx_rms dx_peak min_rms min_peak fixed_rms fixed_peak min_delta_s segments wrong_sign scans warnings",
        summary,
    )
    print("binary topology", summary, flush=True)


if __name__ == "__main__":
    main()
