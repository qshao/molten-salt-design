"""Independent integer witnesses, alternate vapour conventions and event stress."""

import numpy as np
from dataclasses import replace
from base30 import MAIN, R, save, feed, T, X, BG
from gates30 import V, FEED, TEST, laws, correction, label, solidcases
from separation import FAMILY, REFS
from pathscores import batch, CENTER
from phase_reference import fusion
from vapor28 import infer
from bench30 import CASES

# Positive weights on D(V), L/K/LC at X, N/K at the second feed and upper pressure.
WEIGHTS = {
    "balanced": np.array([486725, 96241, 150334, 231225, 35474, 0, 0]),
    "union": np.array([541630, 79429, 98629, 222534, 12669, 28574, 16534]),
}
HOT = feed(0.1)


def vector(m, t, h, b, law=None, proj="kohler"):
    def mu(x, u):
        a = m.build(x).partials(u)[0] + correction(law, x, u, proj)[1]
        return a + R * u * np.log(np.where(x > 0, x, 1))

    li, _, k, c = mu(X, h)
    _, n, bk, _ = mu(HOT, b)
    gap = (
        m.build(V).bulk(t)[0]
        + R * t * (V @ np.log(V))
        + correction(law, V, t, proj)[0][0]
    )
    pressure = m.build(FEED).partials(T)[0][-1] + correction(law, FEED, T, proj)[1][-1]
    return np.array([gap, -li, -k, -0.5 * (li + c), -n, -bk, -pressure])


def shifts(t, h, b):
    m = batch(MAIN, "LNKC").model

    def state(x, u):
        a = m.build(np.tile(x, (441, 1)))
        s = np.full(441, u)
        return a.partials(s)[0], a.bulk(s)[0]

    p = state(X, h)[0]
    y = state(HOT, b)[0]
    a = np.column_stack(
        [
            state(V, t)[1],
            -p[:, 0],
            -p[:, 2],
            -0.5 * (p[:, 0] + p[:, 3]),
            -y[:, 1],
            -y[:, 2],
            -state(FEED, T)[0][:, 3],
        ]
    )
    return a - a[CENTER]


def standards(t, h, b):
    rows = []
    for ref, mid, ss, d, *_ in solidcases(t):
        if ss == "absent":
            continue
        c = replace(MAIN, reference=ref, middle=mid).crust("LNKC")
        rows.append(
            [
                V @ d,
                -fusion(0, h, c.ref)[0],
                -fusion(2, h, c.ref)[0],
                -c.standard(h)[2, 0],
                -fusion(1, b, c.ref)[0],
                -fusion(2, b, c.ref)[0],
                0,
            ]
        )
    return np.array(rows)


def audit(t, h, b):
    rows = []
    members = []
    for law in laws():
        for proj in ("kohler", "muggianu"):
            if law is None and proj != "kohler":
                continue
            for bg, c in BG.items():
                rows.append(vector(c.model, t, h, b, law, proj))
                members.append("free" not in label(law))
    for q in (FAMILY | REFS).values():
        rows.append(vector(q.crust("LNKC").model, t, h, b))
        members.append(False)
    a = np.array(rows)
    s = standards(t, h, b)
    d = shifts(t, h, b)
    for group, w in WEIGHTS.items():
        v = w / w.sum()
        z = a[members] if group == "balanced" else a
        for method, n in [
            ("piecewise", 2),
            ("piecewise", 0),
            ("first", 2),
            ("thesis", 0),
        ]:
            limit = infer(0.538, method, n)[2]
            rest = (z @ v).max() + (s @ v).max() + (d @ v).max()
            yield [t, h, b, group, len(z), method, n, limit, rest + limit * v[-1], *w]


def comparison():
    from pathscores import at_tie, highest
    from separation import FEEDS
    from gates30 import pressure
    from portion28 import EXACT
    from bench30 import errors

    low = np.array([660.8, 661.3, 660.8, 663.3])
    for q in CASES:
        c = q.crust("LNKC")
        lab, v, status = at_tie(c, "light")
        valid = (
            status == "ok"
            and v["kind"] == "eutectic"
            and np.linalg.solve(v["solids"].T, FEEDS.T).min() > 0
        )
        mu = c.model.build(FEED).partials(T)[0, -1]
        hot = highest(c.prepare(HOT), lo=550.0)[0]
        alt = highest(c.prepare(EXACT), lo=550.0)[0]
        cold = highest(q.crust("LKC").prepare(X[[0, 2, 3]]), lo=550.0)[0]
        yield [
            q.name,
            pressure(mu),
            (pressure(mu) - 0.52) / 0.018,
            cold,
            hot,
            (hot - 729.5) / 3,
            alt,
            alt - 726.05,
            *([v["t"], *errors(v["t"] - low), v["t"] - 651.75] if valid else [""] * 4),
        ]


if __name__ == "__main__":
    rows = []
    for t, h, b in [
        (TEST, 661.2, 732.5),
        (658.4, 661.2, 732.5),
        (TEST, 666.2, 732.5),
        (TEST, 661.2, 735.5),
        (651.75, 661.2, 732.5),
    ]:
        rows.extend(audit(t, h, b))
    save(
        "integer",
        "T high hot group laws gas n limit upper V L K LC hotN hotK pressure",
        rows,
    )
    save(
        "events",
        "name pressure scaled ternary hot hot_scaled INL_high INL_err low S6_rms S6_peak INL_low_err",
        list(comparison()),
    )
