"""Independent algebraic, finite-difference, limiting and reconstruction tests."""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog
from numpy.testing import assert_allclose as close
from base import R, TE, TB, GB, H0, HOT, E, D1, D2, save, read, CP, T, A, H, mixing
from shells import GEOM, Shell, PLANS, geometry
from sym import bounds, spectrum
from raw_bound import WT, CLO, CHI, max_slope, COST
from budget import cap
from network import spin
from binary import Binary, liquidus, score, raw_table
from bridge import Star
from coupled import Fluid
from contact import calibrate, Kernel, amplitude, shape, NAMES
from ternary import Mixture
from orient import mean, state, model, fit
from pairing import anneal
from walk import tune, inside
from heavy import prior, transfer
from predict import predict
from four import W, TEMP
from convex import Box, matrix


def thermodynamics(fn, x, t):
    g, h, c, gx, gxx = fn(x, t)[:5]
    eps = 0.03
    high = fn(x, t + eps)
    low = fn(x, t - eps)
    close(h, g - t * (high[0] - low[0]) / (2 * eps), atol=0.00025, rtol=1e-7)
    close(c, (high[1] - low[1]) / (2 * eps), atol=2.0e-6, rtol=2.0e-6)
    dx = 1.0e-5
    hi = fn(x + dx, t)
    lo = fn(x - dx, t)
    close(gx, (hi[0] - lo[0]) / (2 * dx), atol=0.00075, rtol=1e-6)
    close(gxx, (hi[3] - lo[3]) / (2 * dx), atol=0.004, rtol=1.0e-6)

    def mu(v, a):
        return v[0] + np.array([1 - a, -a]) * v[3]

    close(np.array([x, 1 - x]) @ (mu(hi, x + dx) - mu(lo, x - dx)) / (2 * dx), 0.0, atol=0.0008)
    return [g, h, c, gx, gxx]


def enumerate_check():
    for label in GEOM:
        d = len(GEOM[label])
        n, y, l = geometry(label)
        a = np.array(GEOM[label], float)
        a /= np.linalg.norm(a, axis=1)[:, None]
        cos = max(0.0, np.max(a @ a.T - np.eye(d)))
        v, b, w = spectrum(d, cos)
        for j in range(d + 1):
            sub = n == j
            close(np.average(y[sub], weights=np.exp(l[sub])), j * (d - j) / (d - 1), atol=1.0e-10)
            for r in [0.1, 0.6, 1.2, 2.0]:
                assert (
                    w[v == j] @ np.exp(r * b[v == j]) + 1.0e-8 >= np.exp(l[sub] + r * y[sub]).sum()
                )
    for name in PLANS:
        sh = Shell(name)
        for x in [0.07, 0.4, 0.9]:
            close(sh.state(x, 894, 0)[:5], 0.0, atol=1.0e-8)
        tau = np.array([0.1, 0.25, 0.4, 0.55, 0.8])
        low, high = bounds((sh.z1 + sh.z0) / 2, 0.5, tau)
        vals = np.array([-sh.stats(0.5, r)[0] * R for r in tau])
        assert np.all((low <= vals + 1.0e-10) & (high >= vals - 1.0e-10))
        # A computed shell spectrum must satisfy the distribution-free ceiling.
        e = 4400.0
        u = sh.z1 * sh.z0 / (2 * (sh.z1 + sh.z0))
        f = lambda t: sh.state(0.5, t, e)
        h = f(1176)[1]
        hot = (f(1360.0)[1] - h) / 184.0
        cold = (f(1083.0)[1] - f(884.0)[1]) / 199
        val = cap((sh.z0 + sh.z1) / 2, u, -h, 1176.0, 0.5, hot, cold)[0]
        assert (f(TB)[0] - h) / TB <= val + 1.0e-9
    # Independent LP enclosure, bin masses in inverse temperature.
    n = 400
    w = np.repeat(WT, n)
    left = np.linspace(CLO, CHI, n + 1)[:-1].T.ravel()
    right = np.linspace(CLO, CHI, n + 1)[1:].T.ravel()
    dx = (right - left) * 1.0e7
    for k in (0.02, 0.4, 0.9):
        s = k * COST[-1] * 1.0e7
        result = []
        for cost in [left, right]:
            ans = linprog(-w, A_ub=cost[None, :], b_ub=[s], bounds=np.c_[0 * dx, dx])
            assert ans.success
            result.append(-ans.fun)
        assert result[1] - 1e-6 <= max_slope(s, 1.0e7) <= result[0] + 1e-6
    print("Shell moments, log partition envelope, caloric packing and LP passed.")


def spin_check():
    h, j = 168.0, 1340.0
    for t in [TE, 850.0, 1176.0, 1360.0]:
        s = np.array([-1.0, 1.0])
        for z in [0, 1, 2, 3, 8]:
            v = np.array(spin(z, h, j, t))
            close(state(z, h, j, t, dim=1), v[[0, 1, 2, 3, 4, 6]], rtol=1.0e-9, atol=1.0e-9)
            if z == 1:
                g = (
                    -R
                    * t
                    / 2
                    * np.log(np.mean(np.exp((h * (s + s[:, None]) + j * np.outer(s, s)) / t)))
                )
                close(g, v[0], atol=1.0e-9)
            if z == 2:
                mat = np.exp((h * (s + s[:, None]) * 0.5 + 0.5 * j * np.outer(s, s)) / t) / 2
                close(-R * t * np.log(max(np.linalg.eigvalsh(mat))), v[0], atol=1.0e-8)
                u, w = np.polynomial.legendre.leggauss(56)
                M = (
                    np.exp((h * (u[:, None] + u) + j * np.outer(u, u)) / (2 * t))
                    * np.sqrt(np.outer(w, w))
                    / 2
                )
                close(
                    -R * t * np.log(max(np.linalg.eigvalsh(M))), state(z, h, j, t)[0], atol=1.0e-7
                )
            for fun in [lambda temp: spin(z, h, j, temp), lambda temp: state(z, h, j, temp)]:
                g, H, c = fun(t)[:3]
                dg, dh = (np.array(fun(t + 0.01))[:2] - np.array(fun(t - 0.01))[:2]) / 0.02
                close([H, c], [g - t * dg, dh], rtol=1.0e-7, atol=1.0e-6)
        # Independent integral of the bounded scalar projection
        m = mean(h, j, t)
        Z = quad(lambda x: np.exp((h + j * m[3]) * x / t), -1.0, 1.0)[0] / 2
        close(m[0], R * (j * m[3] ** 2 / 2 - t * np.log(Z)), atol=1.0e-9)
    sh = tune(2, 300.0)
    t = 950.0
    a = 1.5 * 300 / t
    close(sh(t)[0], sh.static - R * t * (a + np.log(np.sinh(a) / a)), atol=1.0e-8)
    print("Transfer matrices, angular integral and random walk passed.")


def mixture_check(o, t, x, anchor):
    g, h, c = o.values(x, t, anchor)
    dt = 0.02
    gd, hd = (o.values(x, t + dt, anchor) - o.values(x, t - dt, anchor))[:2] / (2 * dt)
    close([g - t * gd, hd], [h, c], rtol=1.0e-7, atol=0.00008)

    def extensive(v):
        return v.sum() * o.values(v / v.sum(), t, anchor)[0]

    mu = (o.mu(x, t, anchor) - np.log(x)) * R * t
    from base import p

    mu -= p.f.fusion(t)
    close(x @ mu, g, atol=0.0001)
    for e in np.eye(3) * 1.0e-5:
        close((extensive(x + e) - extensive(x - e)) / 2.0e-5, mu[np.argmax(e)], atol=0.0002)
    if o.law == "shared":
        # Direct Hessian vs the symbolic determinant polynomial used in the proof
        u = o.amplitudes(t)[:, 0] / (R * t)
        z = o.z / o.z[0]
        B = o.B if anchor else o.B * 0
        motif = hasattr(o, "lam") and anchor
        if motif:
            B = [o.lam, 0.0, 0.0]
        pol = matrix(
            [Box(float(k)) for k in z], list(map(float, u)), list(map(float, B)), motif=motif
        )
        algebra = sum(float(a.lo) * x[0] ** i * x[1] ** j for (i, j), a in pol.items())
        grad = lambda v: o.mu(v, t, anchor)[:2] - o.mu(v, t, anchor)[2]
        hess = np.array(
            [
                (grad(x + d) - grad(x - d)) / 2.0e-6
                for d in np.array([[1.0, 0, -1], [0, 1.0, -1]]) * 1.0e-6
            ]
        )
        close(algebra, (z @ x) ** 6 * np.prod(x) * np.linalg.det(hess), atol=3.0e-7)
        assert np.linalg.eigvalsh(hess).min() > 0


def run():
    enumerate_check()
    spin_check()
    close(A @ H, CP)
    close(A @ T, 1)
    for idx, t in enumerate([1176.0, 1360.0]):
        k, h, u = mixing(t)
        i = np.searchsorted(k, 0.5)
        close(np.interp(0.5, k, h), [H0 + 17.139563106796, H0 + 17.139563106796 + 184 * HOT][idx])
        close(
            np.linalg.norm(u[i - 1 : i + 1] * [k[i] - 0.5, 0.5 - k[i - 1]]) / (k[i] - k[i - 1]),
            [D1, D2][idx],
        )
    a = calibrate()
    v = fit(0)[0]
    rotor = model(0, *v)[0]
    extra = {"rotor": rotor, "rotor8": model(8, *fit(8)[0])[0]}
    fns = {**{n: amplitude(n) for n in NAMES}, **extra}
    eta = 2 * np.arctanh(a) / np.log(4.1 / 3)
    info = []
    detail = []
    curves = []
    for label, f in fns.items():
        fn = Kernel(f, a)
        close([f(TB)[0], f(1176.0)[1], f(1360.0)[1]], [GB, H0, H0 + 184 * HOT], atol=0.00005)
        if label in extra:
            detail.extend(raw_table(label, fn))
            xe = score(fn)[3]
            xs = np.r_[np.linspace(0.005, xe, 101), np.linspace(xe, 0.995, 101)[1:]]
            ts = np.array([liquidus(fn, x) for x in xs])
            assert np.all(np.diff(ts[:101]) < 0) and np.all(np.diff(ts[100:]) > 0)
            curves.extend([label, x, t] for x, t in zip(xs, ts))
        for x, t in [(0.04, 765.0), (0.34, 900.0), (0.52, 1176.0), (0.87, 1360.0)]:
            g, h, c, gx, gxx = thermodynamics(fn, x, t)
            if label in ["mean", "rotor"]:
                d = predict(x, t, label)
                close([d["Gex_J_mol"], d["Hex_J_mol"], d["Cpex_J_mol_K"]], [g, h, c], atol=5.0e-5)
                close(d["ln_activity_LiF"], np.log(x) + (g + (1 - x) * gx) / (R * t), atol=2e-8)
        m = Mixture(f, eta)
        for anchor in [True, False]:
            mixture_check(m, 850.0, np.array([0.31, 0.39, 0.30]), anchor)
            if anchor:
                close(m.drive(E, TE, True), 0, atol=1e-11)
        for j, (u, w) in enumerate([(0, 1), (0, 2), (1, 2)]):
            x = np.zeros(3)
            x[u], x[w] = 0.7, 0.3
            q = shape((m.z[w] - m.z[u]) / (m.z[w] + m.z[u]), 0.7)[0]
            close(m.values(x, 965, True), q * m.amplitudes(965)[j])
        info.append([label, *score(fn), *m.stats(), W @ np.array([f(t)[1] for t in TEMP])])
    from binary import SCORES
    from ternary import FIELDS

    save("central", "name " + SCORES + " " + FIELDS + " four", info)
    save("rotor_points", "name property xLi T observed uncertainty prediction difference", detail)
    save("rotor_phase", "name xLi T", curves)
    print(
        "Thermal identities, Gibbs-Duhem, extensive partials, polynomial and liquidus checks passed."
    )
    tests = [
        lambda x, t: Shell("wide").state(x, t, 4000.0),
        Binary(Fluid(), np.array([3110.0, 188.0, 1137.0])),
        Binary(Star(), np.array([6200.0, 260.0, 400.0])),
        anneal("rotor", 2.0, a)[0][1],
        inside(tune(4, 600.0), a),
    ]
    for j in (3, 4):
        tests.extend(
            [
                lambda x, t, j=j: prior(j, x, t),
                transfer(rotor, j, 2.0, "static"),
                transfer(rotor, j, 2.0, "equimolar"),
            ]
        )
    for fn in tests:
        for x, t in [(0.25, 853.0), (0.59, 1040.0), (0.77, 1270.0)]:
            thermodynamics(fn, x, t)
    for k in ["rotor", "mean"]:
        assert [v for v in read("four_bound") if v["model"] == k][-1]["unresolved"] == "0"
    from motif import Motif, MAIN

    import flinak
    from base import p

    for label, f in [("rotor", rotor), ("mean", fns["mean"])]:
        o = Motif(f, eta, MAIN)
        v = o.tune()
        assert -0.28 < v[0] < -0.25
        for t, x in [(TE, E), (1100.0, np.array([0.15, 0.13, 0.72]))]:
            mixture_check(o, t, x, True)
            val = flinak.liquid(x, t, label)
            close(
                [val[k] for k in ("Gex_J_mol", "Hex_J_mol", "Cpex_J_mol_K")],
                o.values(x, t, True),
                atol=1.0e-5,
            )
            close(val["ln_activity"], o.mu(x, t, True) - p.f.fusion(t) / (R * t), atol=1.0e-7)
        for row in p.f.ROWS:
            x = np.array(row[1:4]) / 100
            close(flinak.liquidus(x, label), o.liquidus(x), atol=2.0e-6, rtol=0.0)
        close(flinak.liquidus(v[1:4], label), TE, atol=1e-5)
        assert min(v[1:4]) > 0 and abs(sum(v[1:4]) - 1.0) < 1.0e-12
    from base import SE, COLD, DS
    from fusion_bound import MEAS, ERR

    grid = read("motif_grid")
    assert len(grid) == 1764
    for label, expected in [("mean", (441, 266)), ("rotor", (140, 130))]:
        rows = [r for r in grid if r["model"] == label]
        assert len(rows) == len({(r["i"], r["j"]) for r in rows}) == 441
        matched = [
            r
            for r in rows
            if abs(float(r["direct"]) - CP) <= SE
            and abs(float(r["pooled"]) - COLD) <= DS
            and abs(float(r["fusion"]) - MEAS) <= ERR
        ]
        endpoint = sum(abs(float(r["ANL"]) - 749.05) <= 2.10 for r in matched)
        assert (len(matched), endpoint) == expected
    assert min(float(r["min_det"]) for r in read("convex")) > 0.3
    assert len(read("rotors")) == 882 and len(read("stress")) == 2646
    assert all(float(r["tangent_margin"]) > 0 for r in read("stationary"))
    print("Local relaxation, annealed matching, other fluorides and saved results passed.")


if __name__ == "__main__":
    run()
