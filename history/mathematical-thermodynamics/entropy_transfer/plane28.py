"""Necessary conditions for interpreting the low DSC event as a four-solid onset."""

import numpy as np
from scipy.special import xlogy
from base28 import R, save
from competition import branch
from transfer28 import at_tie
from isolated28 import tests
from phase_reference import fusion
from vapor28 import feed

T3 = 661.2
T4 = 661.55
Z = np.array(
    [
        0.001,
        0.002,
        0.005,
        0.01,
        0.015,
        0.02,
        0.025,
        0.03,
        0.04,
        0.05,
        0.06,
        0.07,
        0.08,
        0.10,
        0.115,
        0.15,
        0.20,
        0.25,
    ]
)
X = np.array([0.455, 0.0, 0.3, 0.245])
N = np.eye(4)[1]
BULK = feed(np.array([0.01, 0.03, 0.05, 0.10]))
HSET = (12000.0, 18000.0, 25000.0, 40000.0)


def plane(c, t):
    """Four-solid chemical potentials, relative to the pure solids."""
    assert c.model.sys == "LNKC" and c.ss == "solution"
    rt = R * t
    a, b, d = c.standard(t)
    u = np.exp(-18895 / rt)
    v = (1 - u) * np.exp(-24770 / rt)
    f = (a + b - 2 * d)[0]
    mu = np.r_[0.0, rt * np.log1p(-u), rt * np.log1p(-v), f]
    x = np.array([[1.0, 0, 0, 0], [u, 1 - u, 0, 0], [0, v, 1 - v, 0], [0.5, 0, 0, 0.5]])
    b = np.linalg.solve(x.T, BULK.T).T
    spill = max([f] + [f + branch(mu[2] - f, t, k)[1] for k in ("K", "Cs")])
    return mu, x, b, spill


def standard(c, t):
    return np.array([fusion(i, t, c.ref)[0] for i in c.model.ids])


def excess(m, t, z=Z, x=X):
    """Increment per mole of NaF inserted into the complete face."""
    u = (1 - z[:, None]) * x + z[:, None] * N
    y = np.vstack([x, u])
    g = m.build(y).bulk(t)[0]
    ex = (g[1:] - (1 - z) * g[0]) / z
    return g[0], ex, u


def cost(c, t, z=Z, x=X):
    mu, a, b, s = plane(c, t)
    u = standard(c, t) - mu
    g, ex, y = excess(c.model, t, z, x)
    face = x @ u + R * t * xlogy(x, x).sum() + g
    ideal = R * t * (xlogy(z, z) + xlogy(1 - z, 1 - z))
    total = (1 - z) * face + z * (ex + u[1]) + ideal
    return face, u[1], ex, ideal, total, y, mu, b.min(), s


def stress(c, t, t3, hmax, z=Z):
    """Grant saturation at the experimental three-salt tie with the same solids.

    Hmax is an upper bound along the solid plane between t3 and t.
    The pure K phase in the ternary bounds its chemical potential by 0.
    """
    mu = plane(c, t)[0]
    delta = -X[2] * mu[2] + hmax * max(0.0, 1 - t / t3)
    a = standard(c, t)[1] - mu[1]
    rt = R * t
    b = -rt * (xlogy(z, z) + xlogy(1 - z, 1 - z))
    floor = (b - (1 - z) * delta) / z - a
    optimum = -np.expm1(-delta / rt)
    value = -rt * np.log(optimum) - a
    return delta, a, optimum, value, floor


def interval(c, t, t3, h, ex, z):
    """Maximum allowed arrest from a witness, assuming an unchanged insertion term at t only.

    Report first the necessary T3 for a fixed t, then the analogous Hmax.
    """
    _, a, _, _, _ = stress(c, t, t3, h, z)
    mu = plane(c, t)[0]
    d = (
        -(z * (ex + a) + R * t * (xlogy(z, z) + xlogy(1 - z, 1 - z))) / (1 - z)
        + X[2] * mu[2]
    )
    i = np.argmax(d)
    return z[i], d[i], t / (1 - d[i] / h), d[i] / (1 - t / t3) if t3 > t else np.nan


def run():
    rows = []
    detail = []
    bounds = []
    summaries = []
    failures = []
    for q, m in tests():
        if q.ss != "solution":
            continue
        c = q.crust("LNKC", m)
        key = [q.label, q.size, int(q.host), q.response, m, c.ref, c.middle]
        f = cost(c, T4)
        g = cost(c, T4 - 2.4)
        for t, (face, a, ex, ideal, total, y, mu, mb, s) in zip(
            [T4, T4 - 2.4], [f, g], strict=True
        ):
            direct = (
                c.model.build(y).bulk(t)[0]
                + y @ (standard(c, t) - mu)
                + R * t * xlogy(y, y).sum(axis=-1)
            )
            np.testing.assert_allclose(direct, total, atol=2.0e-8)
            i = np.argmin(total)
            diff = total[i] - (1 - Z[i]) * face
            p = stress(c, t, T3, 25000.0)
            v = interval(c, t, T3, 25000.0, ex, Z)
            measured = excess(c.model, t, np.array([p[2]]))[1][0]
            rows.append(
                key
                + [
                    t,
                    *mu,
                    mb,
                    s,
                    face,
                    Z[i],
                    total[i],
                    diff,
                    a,
                    ex[i],
                    p[0],
                    p[2],
                    p[3],
                    measured,
                    *v,
                ]
            )
            if s > 1.0e-6 or mb <= 0:
                failures.append(key + [t, mb, s])
            if (
                q.size in ("bridge", "common")
                and m == "kohler"
                and q.host
                and q.label == "root"
            ):
                for j, z in enumerate(Z):
                    detail.append(
                        key
                        + [
                            t,
                            z,
                            face,
                            a,
                            ex[j],
                            ideal[j],
                            total[j],
                            p[4][j],
                            ex[j] - p[4][j],
                        ]
                    )
        if (
            q.size == "common"
            and q.host
            and q.label == "root"
            and m == "kohler"
            and q.response == "large:optical:6"
        ):
            for t in [T4 - 2.4, T4, 663.95]:
                for dt in (0.0, 2.0, 5.0, 10.0, 15.0, 20.0):
                    for h in HSET:
                        p = stress(c, t, T3 + dt, h)
                        v = interval(c, t, T3 + dt, h, cost(c, t)[2], Z)
                        bounds.append([t, T3 + dt, h, *p[:4], *v])
        if m == "kohler" and q.label in ("root", "static"):
            labels, k, status = at_tie(q.crust("LKC", m), "light")
            row = [status] + (
                [k["t"], *k["x"], k["amounts"] @ k["latent"]] if k else [""] * 5
            )
            labels, quad, status = at_tie(c, "light")
            row += [status] + (
                [quad["t"], *quad["x"], quad["amounts"] @ quad["latent"]]
                if quad
                else [""] * 6
            )
            summaries.append(key + row + [k["t"] - quad["t"] if k and quad else ""])
    key = "trial size host response method ref middle "
    save(
        "onset_plane",
        key
        + "T muL muN muK muC min_bulk spill face z total insertion Na_base Na_ex delta zstar required model_increment zwit need_abs T3min Hmin",
        rows,
    )
    save(
        "onset_insertion",
        key + "T z face standard increment ideal gap floor margin",
        detail,
    )
    save(
        "onset_limit",
        "T T3 Hmax delta Na_base zstar required zwit need_abs T3min Hmin",
        bounds,
    )
    save("onset_failures", key + "T min_bulk spill", failures)
    save(
        "onset_split",
        key + "status3 T3 Li3 K3 Cs3 H3 status4 T4 Li4 Na4 K4 Cs4 H4 shift",
        summaries,
    )


if __name__ == "__main__":
    run()
