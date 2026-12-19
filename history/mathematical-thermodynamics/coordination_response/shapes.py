"""Geometry checks for the liquid and all three binary coexistence curves."""

import numpy as np
from probe import R, LI_K
from intervals import save
from phase import edge, EDGE, BINARIES, binary_root
from model import state, outer, IDENTITY
from environment import VARIANTS, ANCHOR, ANCHOR_ADD, WEIGHT, ADDW, ADDT, FIELD, LABELS, BOND
from population import PURE_CP, FIXED, TILT, RELAX, RAW, DENS
from sharing import CENTRAL
from evaluate import liquidus

CASES = (FIXED, TILT, RELAX, RAW, DENS, *VARIANTS)
DETAILED = (ANCHOR, ANCHOR_ADD, FIXED, RELAX, BOND, LABELS, WEIGHT, ADDW, ADDT, FIELD)


def reversals(y):
    # A flat curve has no turns. Tiny numerical ties are suppressed.
    d = np.diff(y, axis=0)
    d = np.sign(np.where(abs(d) < 1e-9, 0.0, d))
    for k in range(1, len(d)):
        d[k] = np.where(d[k] == 0, d[k - 1], d[k])
    return np.sum(d[1:] * d[:-1] < 0, axis=0)


def screen(model, n, nt):
    grid = np.array([[i, j, n - i - j] for i in range(n + 1) for j in range(n - i + 1)]) / n
    root = np.sqrt(grid)
    ss = outer(root, root)
    minimum = np.full(5, np.inf)
    peak_error = 0.0
    for t in np.unique(np.r_[np.linspace(732.9, 1360.0, nt), LI_K.j]):
        z = state(grid, t, model)
        hess = IDENTITY + ss * z.xx / (R * t)
        ev = np.linalg.eigvalsh(hess)[:, 0]
        cp = grid @ PURE_CP + z.cp
        a = grid[ev.argmin()]
        if ev.min() < minimum[0]:
            loc = [*a, t]
        minimum = np.minimum(minimum, [ev.min(), cp.min(), -cp.max(), z.cp.min(), -z.cp.max()])
        peak_error = max(peak_error, np.max(abs((z.xx @ grid[..., None]))))
    a, b, c, d, e = minimum
    return [model.name, n, nt, len(grid), a, *loc, b, -c, d, -e, peak_error]


def binary_test(m, detail):
    x = np.r_[1.0e-6, 1.0e-4, 0.001, np.linspace(0.005, 0.995, 199), 0.999, 0.9999, 0.999999]
    z = edge(x, (0, 2))
    ts = np.unique(
        np.r_[
            np.linspace(732.9, 1360.0, 401 if detail else 101),
            LI_K.j,
            1121.0,
            1176.0,
            LI_K.j + np.array([-0.1, -0.01, 0.01, 0.1]),
        ]
    )
    cps = []
    hc = []
    curves = []
    for t in ts:
        st = state(z, t, m)
        cps.append(st.cp)
        hs = np.r_[0.0, st.h, 0.0]
        hc.append(reversals(hs))
        if t in [732.9, 1121.0, 1176.0, 1360.0]:
            curves.extend([[m.name, t, i, g, h, c] for i, g, h, c in zip(x, st.g, st.h, st.cp)])
    cp = np.array(cps)
    turns = reversals(cp)
    readings = []
    for a in [1.0e-6, 0.01, 0.03, 0.1, 0.25, 0.5, 0.75, 0.9, 0.97, 0.99, 0.999999]:
        i = np.argmin(abs(x - a))
        readings.append(
            [m.name, x[i], turns[i], ts[cp[:, i].argmax()], cp[:, i].min(), cp[:, i].max()]
        )
    r = [
        m.name,
        len(ts),
        len(x),
        min(hc),
        max(hc),
        min(turns),
        max(turns),
        sum(turns > 1),
        cp.min(),
        cp.max(),
        np.max(abs(np.diff(cp, axis=0) / np.diff(ts)[:, None])),
    ]
    return r, curves, readings


def phases(m):
    rows = []
    for label, pair in zip(EDGE, BINARIES):
        u, t = binary_root(pair, m)
        x = np.r_[np.linspace(0.001, u, 201), np.linspace(u, 0.999, 201)[1:]]
        temps = liquidus(edge(x, pair), CENTRAL, m)
        s = np.diff(temps)
        rows.append([m.name, label, u, t, max(s[:200]), min(s[200:]), reversals(temps)])
    return rows


def run():
    a = []
    b = []
    phase = []
    c = []
    p = []
    for m in CASES:
        dt = m in DETAILED
        a.append(screen(m, 40 if dt else 24, 65 if dt else 25))
        rows, curves, readings = binary_test(m, dt)
        b.append(rows)
        c.extend(curves)
        p.extend(readings)
        if m not in (RELAX, RAW):
            phase.extend(phases(m))
    save(
        "stability",
        "model subdivisions regular_T fractions min_scaled xLi xNa xK T min_total max_total min_excess max_excess max_gibbs_duhem",
        a,
    )
    save(
        "turns",
        "model points_T points_x min_H_turns max_H_turns min_Cp_turns max_Cp_turns multiple min_cp_excess max_cp_excess max_abs_secant",
        b,
    )
    save("phase_shape", "model edge composition T max_step_before min_step_after turns", phase)
    save("curves", "model T xLi g h cp", c)
    save("heat_peaks", "model xLi turns peak_T low high", p)


if __name__ == "__main__":
    run()
