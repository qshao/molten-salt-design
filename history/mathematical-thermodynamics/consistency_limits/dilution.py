"""Test sodium interruption of Li-K ordering. Central coefficients only."""

import numpy as np
from base27 import R, CENTRAL, save
from cages import GATES, geometry, response, spin_limit, factors, result, corrected
from phase import NOMINAL, ASSAY, MASS
from population import PURE_CP
from motif_check import DB, CALVET, invariant
from semigrand import select, same_T, energy_chords, signed, whiten

G = GATES["trace"]
T0 = 732.9


def raw(x, t, mode, n):
    p, _, a, _ = geometry(x)
    z = p.sum(axis=-1)
    if n == 0:
        w, v = factors(T0, "frozen")
        active = z[..., None] ** w @ v[0]
    else:
        active = z**n
    _, h, j = CENTRAL
    r, d, _, dd, _ = response(p, t, G, True)

    def order(J):
        m, y, u, s = spin_limit(t, h * r, J)
        f = R * (0.5 * J * m * m - t * np.log(np.cosh(y)))
        e = -R * (h * (r - d) * m + 0.5 * J * m * m)
        c = R * u / s * (y - h * d / t) ** 2 + R * h * m * (dd - d) / t
        return np.stack([f, e, c])

    q = order(j)
    change = (active - 1) * q if mode == "sites" else order(j * active) - q
    return a * change


def field(x, mode, n, anchor):
    f, h, _ = raw(x, T0, mode, n)
    if anchor == "hot":
        h = raw(x, 1176.0, mode, n)[1]
    if anchor == "free":
        h = 0.0

    def at(t):
        u, v, w = raw(x, t, mode, n)
        return u - h - t / T0 * (f - h), v - h, w

    return at


def derivatives(x, mode, n, anchor, step=2.0e-5):
    # Sum-conserving paths e_i-x give partial molar increments with the
    # mixture value added. All calls here use interior states only.
    x = np.atleast_2d(x)
    u = x[:, None, :]
    dx = step * (np.eye(3) - u)
    z = np.concatenate([u, u + dx, u - dx], axis=1)
    assert z.min() > 0
    point = field(z, mode, n, anchor)

    def at(t):
        f, h, c = point(np.asarray(t)[..., None])
        return f[:, 0, None] + (f[:, 1:4] - f[:, 4:]) / (2 * step), h[:, 0], c[:, 0]

    return at


def predictions(x, mode, n, anchor):
    at = derivatives(x, mode, n, anchor)
    a, b = 690.0, 1200.0

    def fun(t):
        # Add increments to the precursor partial molar Gibbs energies
        # before the solid solubility calculation.
        from evaluate import fusion

        mu = result(x, t, G)[1] + at(t)[0]
        a, b, c = np.moveaxis(
            np.log(x) + (mu + fusion(t)) / (R * np.asarray(t)[..., None]), -1, 0
        )
        return np.max(
            [
                a,
                np.logaddexp(b, a - 18895 / (R * t)),
                np.logaddexp(c, b - 24770 / (R * t)),
            ],
            axis=0,
        )

    for _ in range(36):
        t = (a + b) * 0.5
        ok = fun(t) > 0
        a = np.where(ok, t, a)
        b = np.where(ok, b, t)
    return t


def sample(mode, n, anchor):
    # Finite check only. The additional ternary response has no certificate.
    x = (
        np.array([[i, k, 20 - i - k] for i in range(1, 20) for k in range(1, 20 - i)])
        / 20
    )
    D = np.array([[1.0, 0], [0, 1], [-1, -1]])
    step = 1.0e-4
    dirs = np.array(
        [[0.0, 0], [1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [-1, -1], [1, -1], [-1, 1]]
    )
    points = x[:, None, :] + step * dirs @ D.T
    at = field(points, mode, n, anchor)
    ref = D.T @ (np.eye(3) / x[:, None, :]) @ D
    floor = 10.0
    min_cp = np.inf
    for t in np.linspace(733, 1360, 17):
        f, h, c = at(t)
        _, cp, xx = corrected(x, t, G)
        y = f.T
        a = y[1] + y[2] - 2 * y[0]
        b = y[3] + y[4] - 2 * y[0]
        d = (y[5] + y[6] - y[7] - y[8]) / 4.0
        q = np.stack([a, d, d, b], axis=-1).reshape(-1, 2, 2) / step**2
        rel = whiten(ref + (D.T @ xx @ D + q) / (R * t), ref)
        floor = min(floor, rel.min())
        min_cp = min(min_cp, min(c[:, 0] + cp + x @ PURE_CP))
    return floor, min_cp


def main():
    rows = []
    details = []
    z, x = select(1200)
    out = same_T(z, x, 1200, (G, "flat"))
    i, k = out["ij"]
    far = out["far"]
    denom = out["norm"]
    v, te, hf = invariant("flat", model=G)
    idx = 220
    a, d, y = CALVET.T
    t = np.arange(500.0, 701.0, 50.0) + 273.15
    anl = np.array([1.63, 1.64, 1.65, 1.64, 1.66])
    mol = NOMINAL @ MASS
    ideal = NOMINAL @ PURE_CP
    cp = np.array([corrected(NOMINAL, u, G)[1] for u in t])
    sec = (result(NOMINAL, a + d, G)[0] - result(NOMINAL, a, G)[0]) / d
    for mode, n in [
        ("sites", 0),
        ("sites", 1),
        ("sites", 2),
        ("coupling", 1),
        ("coupling", 2),
        ("coupling", 0),
        ("sites", 3),
    ]:
        for anchor in ("free", "cold", "hot"):
            args = mode, n, anchor
            at = field(NOMINAL, *args)
            pred = (cp + ideal + at(t)[2]) / mol
            cal = (sec + ideal + (at(a + d)[1] - at(a)[1]) / d) / mol
            pts = np.vstack([ASSAY, DB[:, 1:4] / 100.0])
            vals = predictions(pts, *args)
            # Composition fixed at the trace invariant, negligible G error
            # near 732.9 K. Recompute the actual three-phase intersection.
            from scipy.optimize import root

            def fn(y):
                w = np.array([[y[0], y[1], 1 - y[0] - y[1]]])
                from evaluate import fusion

                t = y[2]
                mu = result(w, t, G)[1] + derivatives(w, *args)(t)[0]
                a, b, c = (np.log(w) + (mu + fusion(t)) / (R * t))[0]
                return [
                    a,
                    np.logaddexp(b, a - 18895 / (R * t)),
                    np.logaddexp(c, b - 24770 / (R * t)),
                ]

            root0 = root(fn, [*v[idx, :2], te[idx]], tol=1.0e-10)
            assert max(abs(root0.fun)) < 1.0e-8
            X, Y, T = root0.x
            w = np.array([X, Y, 1 - X - Y])
            u = np.exp(-18895 / (R * T))
            j = (1 - u) * np.exp(-24770 / (R * T))
            amount = w[2] / (1 - j)
            moles = (w[1] - amount * j) / (1 - u)
            heats = (
                [14518.0, 10847.0, 13763.0]
                - T**2 * np.array([0.008709, 0.004950, 0.007211])
                + T * np.array([21.494, 23.978, 20.962])
                - 2 * np.array([265000.0, 107000.0, 0.0]) / T
            )
            heat = (
                w @ heats
                + result(w, T, G)[0]
                + field(w, *args)(T)[1]
                - amount * j * 24770
                - moles * u * 18895
            )
            dm, dh, dc = derivatives(x, *args)(1200.0)
            change = np.sum((dm[i] - dm[k]) * (x[i] - x[k]), axis=1)
            q = ((out["diff"] + change - out["bet"]) / denom)[far]
            _, sel, e0, e, c0, c, _ = energy_chords(
                z, x, dict(out, h=out["h"] + dh, c=out["c"] + dc)
            )
            limits = sample(*args)
            rows.append(
                [
                    *args,
                    vals[0],
                    T,
                    heat,
                    *w,
                    *signed(vals[1:] - DB[:, -1])[1::2],
                    np.mean(pred),
                    *signed(pred - anl)[1::2],
                    *signed(cal - y)[1::2],
                    *signed(q)[1::2],
                    *signed((e - e0)[sel])[1::2],
                    *signed((c - c0)[sel])[1::2],
                    *limits,
                ]
            )
            details.extend([[*args, u, y0, h0] for u, y0, h0 in zip(t, anl, pred)])
    save(
        "dilution",
        "mode n anchor assay eutectic fusion Li Na K db_rms db_max Cp_mean ANL_rms ANL_max Cal_rms Cal_max slope_rms slope_max energy_rms energy_max heat_rms heat_max min_rel min_cp",
        rows,
    )
    save("dilution_heat", "mode n anchor T observed prediction", details)


if __name__ == "__main__":
    main()
