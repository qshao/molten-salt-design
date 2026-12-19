"""Thermal validation and stress of polarization ratios."""

import numpy as np
from base28 import save, metrics
from induction import AMP, thermo, make
from rb_cycle import X, MINT, MAXT, PURE, mixture, cp, FUS
from drop_heat import points, PRINTED, slope
import heavy_transfer as ht
from binary import inherited
from phase_reference import fusion
from shape_tests import turns

PANEL = "rms_z max_z OR_rms OR_peak OR_change OR_rms_z OR_max_z OR_rise bridge_fusion rise_to_H Hmax Hmin heat_min heat_max Hturns Hmulti"
THERMAL = ("axis", "rotor", "triple", "two_axis", "spin")
SCALES = ("fixed", "melt", "force", "pair", "harmonic")


def dataset(j):
    for i, x, y, b in PRINTED:
        if j == i:
            t, h, s, n = points(j, x)
            yield x, t, slope(t, s), y, b


def baseline(j, x, ref="SP"):
    p = ht.PURE[j] if (ref == "SP" or j == 3) else 70.56
    return x * ht.PURE[0] + (1 - x) * p


def drop(e, ref="SP"):
    rows = []
    for x, t, v, y, b in dataset(e.j):
        a = e.excess(np.asarray(x))
        p = baseline(e.j, x, ref)
        h = a(t)[1]
        pred = p + h @ v
        rows.append([x, y, b, p, pred, pred - y, (pred - y) / b])
    return rows


def ornl(e):
    t = np.linspace(MINT, MAXT, 382)
    at = e.excess(np.asarray(X))
    _, h, c = at(t)
    pred = PURE + c
    ref = cp(t)
    r = pred - ref
    w = r / (0.1 * ref)
    rise = h[-1] - h[0] + (t[-1] - t[0]) * PURE - (mixture(MAXT) - mixture(MINT))
    u = at(np.array([FUS, ht.REF[3][1]]))[1]
    pure = X * fusion(0, FUS)[1] + (1 - X) * fusion(3, FUS)[1]
    return [
        np.mean(r * r) ** 0.5,
        max(abs(r)),
        pred[-1] - pred[0],
        np.mean(w * w) ** 0.5,
        max(abs(w)),
        rise,
        pure + u[0],
        u[1] - u[0],
    ]


def shape(e, grid=None):
    if grid is None:
        t = np.linspace(710, 1360, 66)
        x = np.linspace(0.005, 0.995, 199)
    else:
        t, x = grid
    _, h, c = e.excess(x)(t[:, None])
    cc = c + baseline(e.j, x)
    n = turns(np.pad(h, [(0, 0), (1, 1)]), tol=1.0e-6)
    return [h.max(), h.min(), cc.min(), cc.max(), n.max(), np.sum(n > 1)]


def quick(e):
    a = drop(e)
    w = np.array(a)[:, -1]
    return [*metrics(w)[::4], *(ornl(e) if e.j == 3 else [np.nan] * 8), *shape(e)]


def transfer():
    # Precompute unit response rows. No calibration to measured heat capacities.
    summary = []
    detail = []
    for j in (3, 4):
        for key in THERMAL:
            for s in SCALES:
                e = make(j, key, "common", s)
                rows = drop(e)
                tb, th = ht.REF[j]
                for k, z in AMP.items():
                    w = z[j]
                    a = []
                    for x, y, b, p, pred, _, _ in rows:
                        v = p + w * (pred - p)
                        u = (v - y) / b
                        a.append(u)
                        detail.append([j, key, k, s, x, y, b, v, v - y, u])
                    if j == 3:
                        A = ornl(make(j, key, k, s))
                        static_gap = A[6] - 55 * 70.7 * 4.184
                    else:
                        A = [np.nan] * 8
                        static_gap = np.nan
                    # H-profile coherence makes a sign reversal uniform in composition.
                    state = thermo(j, key, np.array([710.0, tb, th, 1360.0]), s)
                    hn = ht.prior(j, 0.5, th)[1] + w * (state[1] - state[1, 2])
                    summary.append(
                        [j, key, k, s, w, *metrics(a)[::4], *A, static_gap, *hn]
                    )
    save(
        "heat_models",
        "j law proxy energy scale rms_z peak_z OR_rms OR_peak OR_change OR_rms_z OR_max_z OR_rise fusion_pure rise_to_H fusion_gap H710 Htb Hth H1360",
        summary,
    )
    save("heat_drop", "j law proxy energy xLi obs width pred err z", detail)


def main():
    transfer()
    rows = []
    points = []
    for j in (3, 4):
        for k in ("old", "coherent", "trace", "dipole"):
            e = inherited(j, k)
            rows.append([j, k, *quick(e)])
            for a in drop(e):
                points.append([j, k, *a])
    save("heat_parent", "j law " + PANEL, rows)
    save("heat_parent_points", "j law xLi y width baseline model delta z", points)


if __name__ == "__main__":
    main()
