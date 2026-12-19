"""Pair-property transfer from Li-Na and Li-K to Na-K. No ternary data."""

import numpy as np
from itertools import product
from scipy.optimize import brentq, root
from base import p, R, TE, TB, HERE, H0, D2, HOT, save
from contact import Kernel, amplitude, na_amplitude as na_amplitude, weight, calibrate, NAMES


def holm():
    a = np.loadtxt(HERE / "inputs" / "holm.csv", skiprows=1, delimiter=",")
    x = (a[:, 0] - 89.5) / (1386.0 + 2 * (a[:, 1] - 39) / 935)
    tick = np.array([650, 750, 850, 950])
    l = np.array([975, 736, 494, 255])
    r = np.array([969, 730, 489, 251])
    t = np.array(
        [
            np.interp(-y, -(l + v * (r - l)), tick)
            if y >= (l[-1] + v * (r[-1] - l[-1]))
            else 950 + 100 * ((l[-1] + v * (r[-1] - l[-1])) - y) / 239
            for v, y in zip(x, a[:, 1])
        ]
    )
    return x, t + 273.15


def nak(t, ver="text"):
    h, s = {
        "text": (-355.0, -2.541),
        "appendix_neg": (-335.0, -2.541),
        "appendix_pos": (-335.0, 2.541),
    }[ver]
    return np.array([h - t * s, h, 0.0]) / 4


def phase_nak(fun):
    def drive(x, t):
        g, h, c, gx, gxx = fun(x, t)
        mu = np.log([x, 1 - x]) + (p.f.fusion(t)[1:] + g + np.array([1 - x, -x]) * gx) / (R * t)
        return np.array([mu[0], np.logaddexp(mu[1], mu[0] - 24770 / (R * t))])

    sol = root(lambda y: drive(*y), [0.4, 990.0])
    assert sol.success and max(abs(sol.fun)) < 1.0e-7
    x, obs = holm()
    pred = np.array([brentq(lambda t: max(drive(v, t)), 780.0, 1400.0) for v in x])
    return [*sol.x, *p.metrics(pred - obs)], pred


Z = np.array([3.0, 3.8, 4.1])
RAD = np.array([1.845, 2.2, 2.7])
I, J = np.triu_indices(3, 1)


def metric(z):
    return 2 * (1 / z[I] + 1 / z[J])


def response(r=RAD, z=Z**0.5, elastic=1.0, electric=-2.0):
    u = metric(z)
    plus = r**elastic if elastic else np.log(r)
    neg = r**electric
    m = np.c_[(plus[I] - plus[J]) ** 2, -((neg[I] - neg[J]) ** 2)] / u[:, None]
    return m, m[2] @ np.linalg.inv(m[:2])


def gram(vals, z):
    a, b, c = metric(z) * vals
    return np.array([[a, (a + b - c) / 2], [(a + b - c) / 2, b]])


def project(a, b, exp=0.5, r=RAD):
    z = Z**exp
    q = metric(z)
    d = np.sqrt(q[:2] * -np.array([a, b]))
    lo = (d[0] - d[1]) ** 2 / q[2]
    m, w = response(r, z)
    coeff = np.linalg.solve(m[:2], [a, b])
    return lo, *coeff, *(m[2] * coeff), w @ [a, b]


def run():
    data, rows = [], []

    def add(name, f, a=0.0):
        sc, vals = phase_nak(Kernel(f, a))
        x, obs = holm()
        rows.append([name, a, *f(1360.0), *f(992.15), *sc])
        data.extend([name, v, t, y, y - t] for v, t, y in zip(x, obs, vals))

    for ver in ["text", "appendix_neg", "appendix_pos"]:
        add(ver, lambda t: nak(t, ver))
    add("warm", nak, weight(3.8, 4.1, 0.5))
    diag = []
    metric(Z**0.5)
    for name in NAMES:
        f = amplitude(name)
        for label, r, z in [
            ("binary", RAD, Z),
            ("volume", np.array([1.96, 2.31, 2.69]), np.array([3.73, 4.09, 4.68])),
        ]:
            m, w = response(r, z**0.5)

            def pred(t):
                return w @ np.array([na_amplitude(t), f(t)])

            add(name + "_" + label, pred, weight(z[1], z[2], 0.5))
            for t in [TE, TB, 922.06, 992.15, 1176.0, 1360.0]:
                vals = np.stack([na_amplitude(t), f(t), nak(t)])
                np.linalg.solve(m[:2], vals[:2])
                for tag, v in zip(["G", "H", "Cp", "S"], [*vals.T, (vals[:, 1] - vals[:, 0]) / t]):
                    eig = np.linalg.eigvalsh(gram(v, z**0.5))
                    diag.append(
                        [name, label, t, tag, *v, *eig, *np.linalg.solve(m[:2], v[:2]), w @ v[:2]]
                    )
    save(
        "third_binary", "name a G1360 H1360 Cp1360 G992 H992 Cp992 xNa T phase_rms phase_max", rows
    )
    save("holm_points", "name xNa obs prediction difference", data)
    save(
        "signature",
        "model geometry T property LiNa LiK NaK eigen1 eigen2 strain induction prediction",
        diag,
    )
    stress = []
    for exp, li, na, k, delta in product(
        [0.0, 0.5, 1.0], [1.84, 1.845, 1.85], [2.18, 2.20, 2.22], [2.68, 2.70, 2.72], [-D2, 0.0, D2]
    ):
        h = H0 + HOT * 184 + delta
        stress.append([exp, li, na, k, delta, *project(-7381 / 4, h, exp, np.array([li, na, k]))])
    save(
        "triangle",
        "exponent rLi rNa rK H_shift metric_min strain induction positive negative H_pred",
        stress,
    )
    a = calibrate()
    print("hot-only asymmetry", a)
    print("binary geometry", project(-7381 / 4, H0 + HOT * 184))
    print(
        "volume",
        response(np.array([1.96, 2.31, 2.69]), np.sqrt([3.73, 4.09, 4.68]))[1]
        @ [-7381 / 4, H0 + HOT * 184],
    )
    print("summary")
    for r in rows[:6]:
        print(r[0], np.round(r[2:], 2))


if __name__ == "__main__":
    run()
