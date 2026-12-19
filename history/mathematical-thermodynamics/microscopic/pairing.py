"""Is the fixed population of unlike contacts defensible? Test exact annealed matching."""

import numpy as np
from scipy.optimize import root
from functools import lru_cache
from base import R, TB, H0, GB, HOT, COLD, TE, save, D1, D2, CP, SE, DS, OUT
from contact import calibrate, Kernel
from binary import score, SCORES
from orient import mean, fit, model
from network import spin
from ternary import Mixture, FIELDS
from fusion_bound import MEAS, ERR
from multiprocessing import Pool
from itertools import product


def equilibrate(x, t, a, cap, state):
    """D_i=4/(1+-a) stubs. cap=1 gives one unlike pair at random at x=.5.
    Contact g/RT is reduced by cap so the fixed-population limit is identical.
    """
    g, h, c = state
    L = 4 / (1 + a)
    K = 4 / (1 - a)
    u, v = L * x, K * (1 - x)
    s = u + v
    phi = g / (cap * R * t)
    n = 2 * u * v / (s + np.sqrt((u - v) ** 2 + 4 * u * v * np.exp(2 * phi)))
    r = u * v / s
    left = u - n
    right = v - n
    # At equilibrium, cross and entropy terms in n cancel.
    mu1 = 0.5 * L * np.log(left * s / u**2)
    mu2 = 0.5 * K * np.log(right * s / v**2)
    chi = 1 / (1 / n + 0.5 / left + 0.5 / right)
    nx = 0.5 * chi * (L / left - K / right)
    scale = cap * R * t
    gxx = (
        0.5
        * scale
        * (
            L * (L - nx) / left
            + K * (K + nx) / right
            + (L - K) ** 2 / s
            - 2 * L * L / u
            - 2 * K * K / v
        )
    )
    return np.array(
        [
            scale * (x * mu1 + (1 - x) * mu2),
            n * h,
            n * c + chi * h * h / (cap * R * t * t),
            scale * (mu1 - mu2),
            gxx,
            n,
            r,
        ]
    )


def conditional(mode, h, J, t):
    if mode == "rotor":
        return mean(h, J, t)[:3]
    if mode == "binary":
        return np.array(spin(0, h, J, t)[:3])
    if mode == "tree":
        return np.array(spin(8, h, J, t)[:3])
    raise ValueError(mode)


def anneal(mode, cap, a):
    seeds = {
        "rotor": [-2.07, 0.67, 1.74],
        "binary": [-2.4, 0.285, 0.786],
        "tree": [-2.34, 0.26, 0.87],
    }

    def make(par):
        u, h, J = par * 1.0e3

        @lru_cache(maxsize=2048)
        def amp(t):
            return conditional(mode, h, J, t) + [u, u, 0.0]

        return lambda x, t: equilibrate(x, t, a, cap, amp(t))

    def error(par):
        f = make(np.clip(par, [-7.0, 1e-6, 0.0], [7.0, 5.0, 5.0]))
        g, l, r = f(0.5, TB), f(0.5, 1176.0), f(0.5, 1360.0)
        return [(g[0] - GB) / 1000.0, (l[1] - H0) / 1000.0, (r[1] - l[1]) / 184 - HOT]

    output = []
    for start in (
        seeds[mode],
        [-2.0, 0.2, 1.5],
        [-1.0, 0.05, 2.8],
        [-1.0, 1.0, 0.3],
        [-3.0, 0.5, 2.5],
    ):
        ans = root(error, start)
        if max(abs(ans.fun)) < 1e-7 and min(ans.x[1:]) > 0 and max(abs(ans.x)) < 10:
            if all(np.linalg.norm(ans.x - p) > 1e-5 for p in output):
                output.append(ans.x)
    return [(v * 1.0e3, make(v)) for v in output]


def trial(zij):
    z, i, j = zij
    dh = (i - 10) * D1 / 10
    hot = HOT + ((j - 10) * D2 / 10 - dh) / 184
    starts = None if z == 0 else [[0.64, 1.84], [0.35, 2.5]]
    v = fit(z, dh=dh, hot=hot, starts=starts)
    if not v and z:
        v = fit(z, dh=dh, hot=hot)
    if len(v) != 1:
        return [
            z,
            i,
            j,
            dh,
            hot,
            len(v),
            *[np.nan] * (10 + len(SCORES.split()) + len(FIELDS.split())),
        ]
    h, J = v[0]
    f, u = model(z, h, J, dh=dh)
    assert np.allclose(
        [f(TB)[0], f(1176)[1], f(1360)[1]], [GB, H0 + dh, H0 + dh + 184 * hot], atol=2.0e-5, rtol=0
    )
    a = calibrate()
    m = Mixture(f, 2 * np.arctanh(a) / np.log(4.1 / 3))
    tt = np.linspace(TE, 1360.0, 81)
    cp = np.array([f(t)[2] for t in tt])
    turns = np.sum(np.diff(cp)[:-1] * np.diff(cp)[1:] < 0)
    return [
        z,
        i,
        j,
        dh,
        hot,
        1,
        u,
        h,
        J,
        f(TE)[0],
        f(1360)[0],
        f(TE)[1],
        min(cp),
        max(cp),
        tt[cp.argmax()],
        turns,
        *score(Kernel(f, a)),
        *m.stats(),
    ]


def run():
    out = []
    a = calibrate()
    for mode in ["rotor", "binary", "tree"]:
        for cap in [0.5, 1, 2, 4, 10, 100]:
            for v, f in anneal(mode, cap, a):
                cp = np.array(
                    [
                        f(x, t)
                        for x in np.linspace(0.02, 0.98, 25)
                        for t in [TE, TB, 970.0, 1176.0, 1360.0]
                    ]
                )
                out.append(
                    [
                        mode,
                        cap,
                        *v,
                        f(0.5, TB)[5],
                        f(0.5, 1176)[5],
                        min(cp[:, 2]),
                        min(cp[:, 4]),
                        *score(f),
                    ]
                )
    save(
        "anneal", "mode capacity static h J n_TB n_1176 min_cp min_excess_curvature " + SCORES, out
    )
    with Pool(6) as pool:
        values = pool.map(trial, product([0, 8], range(21), range(21)), chunksize=4)
    save(
        "rotors",
        "z i j shift hot count static h J gTE g1360 H_TE min_cp max_cp peak_T turns "
        + SCORES
        + " "
        + FIELDS,
        values,
    )
    data = np.genfromtxt(OUT / "rotors.csv", delimiter=",", names=True)
    ref = np.genfromtxt(OUT / "previous.csv", delimiter=",", names=True)
    summaries = []
    for z in [0, 8]:
        rows = data[data["z"] == z]
        ok = rows["count"] == 1
        r = rows[ok]
        direct = abs(r["direct"] - CP) <= SE
        pooled = abs(r["pooled"] - COLD) <= DS
        fus = abs(r["anchored_H"] - MEAS) <= ERR
        phase = (r["phase_rms"] < ref["phase_rms"][ok]) & (r["phase_max"] < ref["phase_max"][ok])
        enthalpy = (r["H1121_rms"] < ref["H1121_rms"][ok]) & (r["H1121_max"] < ref["H1121_max"][ok])
        full = direct & pooled & fus
        summaries.append(
            [
                z,
                len(r),
                *map(
                    sum,
                    [
                        direct,
                        pooled,
                        fus,
                        full,
                        phase,
                        enthalpy,
                        full & phase & enthalpy,
                        full & (r["H1121_in"] >= 8),
                        r["turns"] > 1,
                    ],
                ),
                *[
                    v
                    for k in [
                        "h",
                        "J",
                        "contrast",
                        "phase_rms",
                        "phase_max",
                        "H1121_rms",
                        "H1121_max",
                        "direct",
                        "pooled",
                        "anchored_H",
                    ]
                    for v in [min(r[k]), max(r[k])]
                ],
            ]
        )
        print(summaries[-1][:11], np.round(summaries[-1][11:], 3))
    save(
        "rotor_summary",
        "z matched direct pooled fus full phase H all full_H8 extra_turns "
        + " ".join(
            k + label
            for k in [
                "h",
                "J",
                "contrast",
                "phase_rms",
                "phase_max",
                "H1121_rms",
                "H1121_max",
                "direct",
                "pooled",
                "anchored_H",
            ]
            for label in ["_min", "_max"]
        ),
        summaries,
    )


if __name__ == "__main__":
    run()
