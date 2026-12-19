"""Choose a discriminating enthalpy contrast using the full input grids.

The two temperature-independent nuisance levels and the inverse temperature
term are projected out before estimating the distance of the convex hulls.
"""

import numpy as np
from scipy.optimize import linprog
from base import OUT, CP, SE, COLD, DS, save, vib
from fusion_bound import MEAS, ERR
from rotor_bound import states, coeff, U
from network import spin


def input_rows():
    data = np.genfromtxt(
        OUT / "stress.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    binary = data[(data["name"] == "mean") & (data["roots"] == 1)]
    d = np.genfromtxt(OUT / "rotors.csv", delimiter=",", names=True)
    return d[d["z"] == 0], binary


def generate(tt):
    u, v = input_rows()
    r = states(u["h"], u["J"], tt)
    b = np.array([[spin(0, row["h"], row["J"], t)[1] for t in tt] for row in v]) + np.array(
        [vib(t, "V51", 2)[1] for t in tt]
    )
    return r, b


def best(r, b, t, order):
    # Maximize the gap for fixed L1 norm of enthalpy coefficients.
    # B w >= a and R w <= d. Min d-a. Normalize |w|_1 to 1.
    n = len(t)
    nuisance = np.stack(
        [np.ones(n), (t - 1000.0) / 300.0, 1000.0 / t]
        + [((t - 1000.0) / 300.0) ** p for p in range(2, order + 1)]
    )

    def rows(arg, sgn):
        return np.c_[
            sgn * arg,
            -sgn * arg,
            *(
                [np.ones(len(arg)), np.zeros(len(arg))]
                if sgn < 0
                else [np.zeros(len(arg)), -np.ones(len(arg))]
            ),
        ]

    mat = np.r_[rows(b, -1), rows(r, 1), np.r_[np.ones(2 * n), 0.0, 0.0][None, :]]
    y = np.zeros(len(mat))
    y[-1] = 1.0
    c = np.r_[np.zeros(2 * n), -1.0, 1.0]
    eq = np.c_[nuisance, -nuisance, np.zeros((len(nuisance), 2))]
    res = linprog(
        c,
        A_ub=mat,
        b_ub=y,
        A_eq=eq,
        b_eq=np.zeros(len(eq)),
        bounds=[(0, None)] * (2 * n) + [(None, None)] * 2,
    )
    assert res.success
    w = res.x[:n] - res.x[n : 2 * n]
    assert max(abs(nuisance @ w)) < 1.0e-7 and np.isclose(sum(abs(w)), 1.0)
    assert abs((b @ w).min() - (r @ w).max() + res.fun) < 1.0e-5
    return w


def run():
    t = np.arange(800.0, 1301.0, 50.0)
    r, b = generate(t)
    v, u = input_rows()
    full = lambda a: (
        (abs(a["direct"] - CP) <= SE)
        & (abs(a["pooled"] - COLD) <= DS)
        & (abs(a["anchored_H"] - MEAS) <= ERR)
    )
    summary = []
    coefrows = []
    for gate in [0, 1]:
        A, B = (r[full(v)], b[full(u)]) if gate else (r, b)
        for n in [0, 1, 2, 3]:
            if n == 0:
                w = np.zeros(len(t))
                w[np.searchsorted(t, U[3:9])] = coeff
                w /= sum(abs(w))
            else:
                w = best(A, B, t, n)
            w[abs(w) < 1.0e-10] = 0.0
            gap = (B @ w).min() - (A @ w).max()
            summary.append(
                [
                    gate,
                    n,
                    len(A),
                    len(B),
                    sum(w != 0),
                    *(y for vals in (A @ w, B @ w) for y in [min(vals), max(vals)]),
                    gap,
                    gap / 2,
                    gap / (2 * 1.96 * np.linalg.norm(w)),
                    (b @ w).min() - (r @ w).max(),
                    w @ (t - 1000.0) ** 2,
                ]
            )
            print(gate, n, np.round(summary[-1][4:], 3), np.round(w, 3))
            coefrows.extend([gate, n, x, y] for x, y in zip(t, w))
    save(
        "separation",
        "filtered degree n_rotor n_mean n_T rotor_min rotor_max mean_min mean_max gap bounded rms_noise all_gap quadratic",
        summary,
    )
    save("separation_weights", "filtered degree T weight", coefrows)


if __name__ == "__main__":
    run()
