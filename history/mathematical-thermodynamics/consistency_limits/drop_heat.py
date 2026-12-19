"""Instrument-matched thermal contrasts in reported drop calorimetry.

Use inverse variance as in Beilmann. We never adjust a model to match
an observed slope. Slope and curvature contrasts remove constant offsets.
"""

import numpy as np
from base27 import INPUTS, PARAMS, CENTER, LK, save
from cages import GATES, result
from phase import edge
from population import PURE_CP
from cage_scores import residual, predict
from motif_check import combined
from reevaluate import HEAD, summarize

RAW = np.loadtxt(INPUTS / "beilmann.csv", delimiter=",", skiprows=1)
PRINTED = np.loadtxt(INPUTS / "printed_slopes.csv", delimiter=",", skiprows=1)


def points(j, x):
    cut = RAW[(RAW[:, 0] == j) & (RAW[:, 1] == x)]
    return cut[cut[:, 2].argsort(), 2:].T


def slope(t, b):
    w = b**-2
    u = t - np.average(t, weights=w)
    return w * u / (w @ u**2)


def scatter(t, h, b):
    w = b**-2
    u = t - np.average(t, weights=w)
    c = slope(t, b)
    v = h @ c
    se = (
        w @ ((h - np.average(h, weights=w) - v * u) ** 2) / (len(t) - 2) / (w @ u**2)
    ) ** 0.5
    return v, se


def kernel(t, b):
    """Positive quadrature weights for integral of Cp at the observed knots."""
    q = -np.cumsum(slope(t, b))[:-1] * np.diff(t)
    np.testing.assert_allclose(q.sum(), 1, atol=1e-11)
    assert q.min() > 0
    return q


def curvature(t, sd):
    # Minimum-variance quadratic contrast of the increments. Return the
    # implied derivative of heat capacity when Cp is linear over the window.
    y = t - (t[0] + t[-1]) / 2
    z = np.stack([np.ones_like(y), y, y * y / 2])
    return np.linalg.solve((z / sd**2) @ z.T, z / sd**2)[2]


def assess(t, h, b, n):
    c = slope(t, b)
    s = b / np.sqrt(n)
    q = kernel(t, b)
    levers = [
        scatter(np.delete(t, i), np.delete(h, i), np.delete(b, i))[0]
        for i in range(len(t))
    ]
    v = curvature(t, b)
    return [
        len(t),
        sum(n),
        min(t),
        max(t),
        *scatter(t, h, b),
        np.linalg.norm(c * b),
        np.linalg.norm(c * s),
        *scatter(t, h, s),
        min(levers),
        max(levers),
        q @ ((t[1:] + t[:-1]) / 2),
        v @ h,
        np.linalg.norm(v * b),
        np.linalg.norm(v * s),
    ]


def main():
    table = []
    quads = []
    check = []
    panels = []
    for j, x, y, u in PRINTED:
        t, h, b, n = points(j, x)
        table.append([int(j), x, y, u, *assess(t, h, b, n)])
        q = kernel(t, b)
        for lo, hi, v in zip(t, t[1:], q):
            quads.append([int(j), x, lo, hi, v])
    save(
        "drop_audit",
        "j xLi printed printed_scale points drops Tmin Tmax slope scatter_se propagated_sd prop_sem slope_sem se_sem omit_min omit_max effective_T turn turn_sd turn_sem",
        table,
    )
    save("drop_kernel", "j xLi Tlo Thi weight", quads)
    for name in ["fixed", "add", "pair", "ind_pair", "trace", "dipole"]:
        gate = GATES[name]
        groups, _ = residual(gate)
        _, _, hf, assay = predict(gate, "flat")
        options = {k: [] for k in ("printed", "recovered", "sem", "step")}
        for j, x, y, u in PRINTED[1:4]:
            t, h, b, n = points(j, x)
            a = edge(x, LK)
            p = a @ PURE_CP
            pred = result(a, t, gate, PARAMS)[0] + p * t
            v, se = scatter(t, h, b)
            f = pred @ slope(t, b)
            q = (pred[:, -1] - pred[:, 0]) / (t[-1] - t[0])
            sem = b / np.sqrt(n)
            w, s = scatter(t, h, sem)
            hsem = pred @ slope(t, sem)
            curve = curvature(t, b)
            check.append(
                [
                    name,
                    x,
                    y,
                    u,
                    v,
                    se,
                    f[CENTER],
                    f.min(),
                    f.max(),
                    q[CENTER],
                    hsem[CENTER],
                    w,
                    s,
                    h @ curve,
                    pred[CENTER] @ curve,
                ]
            )
            for k, z in [
                ("printed", (f - y) / u),
                ("recovered", (f - v) / se),
                ("sem", (hsem - w) / s),
                ("step", (q - y) / u),
            ]:
                options[k].append(z)
        for k, d in options.items():
            g = dict(groups, Cp_beil=np.column_stack(d))
            a = combined(g, assay, hf)
            panels.append([name, k, *summarize(a)])
    save(
        "drop_kf",
        "gate xLi printed u slope se weighted min max exact_secant sem_model sem_obs sem_scale turn model_turn",
        check,
    )
    save("drop_panels", "gate convention " + HEAD, panels)


if __name__ == "__main__":
    main()
