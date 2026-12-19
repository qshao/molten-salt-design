"""An exclusion based on the direction of a binary phase boundary, chloride case."""

from itertools import combinations, product
import numpy as np
from scipy.optimize import brentq
from gates36 import LOOKUP
from cage36 import base
from curves36 import chloride
from solids36 import (
    costs,
    standard,
    R,
    save,
    solid_max,
    liquid,
    metrics,
    phase,
)
from experiment36 import key, SAMPLES

W = LOOKUP["axis_bare_d0_strain_ff_single"]
XRAYS = [1 / 3, 0.4, 0.5]
T0, T1 = 730.0, 960.0
S, A = "LC", "Cl"


def mu_rt(law, u, t, kind="table"):
    f, c = costs(S, A, t, kind)
    x = np.array([u, 1 - u])
    return (liquid(law, S, A, x, t) + f + [0, c]) / (R * t)


def saturation_bound(u, w, model="ideal", n=32):
    # On the segment between u-w and u+w mu_L increases and mu_C decreases.
    # Take each component at its most favorable x in each interval.
    x = np.linspace(u - w, u + w, n + 1)

    def mx(t):
        y = np.array([mu_rt(W, v, t) for v in x])
        dl, dc = y[1:, 0], y[:-1, 1]
        if model == "pure":
            return np.maximum(dl, dc).max()
        if model == "ideal":
            return np.logaddexp(dl, dc).max()
        return (
            max(
                solid_max(c, b, 1.0, 0.0, 0.0, float(model))[0]
                for b, c in zip(R * dl, R * dc)
            )
            / R
        )

    if mx(T0) <= 0:
        return T0
    assert mx(T1) < 0
    return brentq(mx, T0, T1, xtol=1.0e-9) + 1.0e-6


def bounds(lo, r, thermal=True):
    """Check signs on x in [lo,r], T in [730,960]."""
    k, c0, c1, b = base(S, A, W.core)
    y = k @ [r, 1 - r]
    z = k @ [lo, 1 - lo]
    assert k[0] > k[1]
    p = c0[0, 1] - b[0, 1]
    j = c1[0, 1]
    assert j > 0
    # F<=0 by Jensen. Lower bound on g''.
    upper = p + j * np.prod(k) / z**3
    convex = 4 * R * T0 - 2 * upper
    # Warming reduces absolute excitation enthalpy. Lower bound pure fusion increments.
    tm, a, b, c, e, f = standard(S, A)
    assert np.all(-2 * c * T1 - e > 0) and (f == 0).all()
    lower = a - c * T0 * T0 - e * T0
    # CsCl transition contributes -1806 + 13.874 T - .008580 T² when active.
    assert min(-1806 + 13.874 * t - 0.008580 * t * t for t in [T0, T1]) > 0
    h = W.response(S, A, T0)[1][0, 1]
    partial = lower + np.minimum(0, p + h + j * k[::-1] / y**2) * np.array(
        [(1 - lo) ** 2, r * r]
    )
    assert convex > 0 and (not thermal or min(partial) > 0)
    return convex, *partial


def proof():
    data = [(u, t, dx, dy) for s, _, u, t, dx, dy in chloride() if s == S]
    rows = []
    worst = []
    checks = []
    for width, threshold in product([0.0, 1.0], XRAYS):
        allowed = [
            (u, t, width * dx, width * dy)
            for u, t, dx, dy in data
            if u + width * dx < threshold
        ]
        pairs = list(combinations(allowed, 2))
        for model in ("pure", 0.02, 0.05, "ideal"):
            vals = []
            for u, t, w, dt in allowed[:-1]:
                if t <= T0 or u - w < 0.14:
                    continue
                ok = bounds(u - w, u + w)
                limit = saturation_bound(u, w, model, 16 if w else 1)
                checks.append([width, threshold, model, u, t, w, dt, *ok, limit])
                for _, (v, y, b, dv) in [(q, p) for q, p in pairs if q[0] == u]:
                    assert v - b > u + w
                    g = bounds(u - w, v + b, False)[0]
                    # For a better fit than epsilon, both predicted temperatures
                    # must be below T1 and the first must exceed T0.
                    bound = max(
                        0.0, min(T1 - t - dt, t - dt - limit, (t - dt - y - dv) / 2)
                    )
                    result = [width, threshold, model, u, t, v, y, g, limit, bound]
                    rows.append(result)
                    vals.append(result)
            worst.append(max(vals, key=lambda r: r[-1]))
    cols = "width threshold solution x1 t1 x2 t2 Gpp_min upper1 minimum_error"
    save("shape_bounds", cols, rows)
    save("shape_witness", cols, worst)
    save(
        "shape_intervals",
        "width threshold solution x t dx dt Gpp_min HL_min HC_min Tmax",
        checks,
    )


def change():
    # Transplant/recenter the historical compound relation as a sensitivity.
    from solids36 import compound, sp_terms, entropy

    out = []
    scores = []
    for law in [W, "35", "SP", LOOKUP["local_mutual_d6_strain_ff_taper"]]:
        for val, method in product(XRAYS + [2 / 3], ["transplant", "rebuild"]):
            err = []
            for i, q in enumerate(SAMPLES):
                if q.id != "LCCl":
                    continue
                if q.tag not in ["anchor", "alternative", "curve"]:
                    continue
                x = np.array(q.x)

                def drive(t):
                    mu = liquid(law, S, A, x, t)
                    v = phase(S, A, t, mu, mode="solutions")
                    mix = sp_terms(S, A, np.array([val, 1 - val]), t)[
                        1
                    ] + R * t * entropy(val)
                    form = (
                        compound(A, t, "mixed")[1]
                        if method == "transplant"
                        else mix - (16340 - 24.519 * t)
                    )
                    return max(v, (mu @ [val, 1 - val] - form, "compound", val))

                y = brentq(lambda z: drive(z)[0], 400.0, 1550.0)
                _, phase_id, frac = drive(y)
                out.append(
                    [key(law), method, val, i, q.tag, x[0], q.t, y, y - q.t, phase_id]
                )
                err.append(y - q.t)
            scores.append([key(law), method, val, *err[:2], *metrics(err[2:])])
    save(
        "stoichiometry",
        "law method x_compound id panel x_liquid observed calc error branch",
        out,
    )
    save(
        "stoichiometry_scores",
        "law method x_compound anchor alt curve_rms curve_peak",
        scores,
    )


if __name__ == "__main__":
    proof()
    change()
