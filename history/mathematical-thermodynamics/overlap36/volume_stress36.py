"""Additional necessary checks for the activation model. No parameter estimation."""

import os
import multiprocessing as mp
from dataclasses import replace
import numpy as np
from scipy.optimize import minimize
from scipy.special import softmax
from scipy.stats import qmc
from volume36 import LIB, ORDER, stability, phase, M, shift, base, access, params
from ladder35 import R, save, read
from multi36 import T, U, host, pure_pressure
from stress36 import design
from fullbound36 import ANIONS
from compatible36 import matrices
from cluster_checks36 import GROUPS
from ten36 import COLUMNS, stats
from audit36 import DATA, LAWS
from rubidium36 import drives, state_args, polar
from cage36 import tangent

BY_NAME = {v.key: v for v in LIB}
NAMES = [
    "off_6_1_1",
    "interchange_18_1_2",
    "interchange_12_6_6",
    "interchange_12_1_2",
    "long_12_1_6",
    "nearest_12_1_6",
]
CHECK = [BY_NAME[k] for k in NAMES]
STRESS = CHECK[:4]
IDX = np.flatnonzero(M)
GRID = [
    (s, a, np.eye(len(s))[i] * (1 - len(s) * e) + e, t)
    for s in [ORDER]
    for a in ANIONS
    for i in range(len(s))
    for e in [0.008, 0.015, 0.04]
    for t in [450.0, 750.0, 1300.0]
]


def perturb(case):
    _, n, arr = case
    r = tuple(arr)
    law = replace(LAWS["C1"], shift=r)
    out = []
    data = []
    ge = []
    for s, a, x, t in GRID:
        D = tangent(x)
        ge.append((s, a, x, t, D, base(s, a, x, t, r)))
    for v in STRESS:
        err = np.full(len(DATA), np.nan)
        for i in IDX:
            q = DATA[i]
            x = np.asarray(q.x)
            temp, k = phase(v, q.s, q.a, x, r)
            err[i] = temp - q.t
        p, d = pure_pressure("piecewise")
        u = law("LNKC", "F", host(U), T) + R * T * shift(v, "LNKC", "F", host(U), r)[0]
        act = np.exp(u[-1] / (R * T))
        pr = p * act + 2 * d * act**2
        low = min(
            1 + np.linalg.eigvalsh(D.T @ (B + shift(v, s, a, x, r)[2]) @ D)[0]
            for s, a, x, t, D, B in ge
        )
        for k in ["transfer", "section_S5", "larger"]:
            out.append([v.key, n, low, pr, k, *stats(err, GROUPS[k])])
        for i in IDX:
            data.append([v.key, n, i, err[i]])
    for f in (params, access, state_args, polar, matrices):
        f.cache_clear()
    return out, data


def state(a, z):
    x = z[:-1]
    return softmax(np.r_[x, 0]), 450.0 + z[-1] * 1050.0


def probe(row):
    law, a = row

    # Seek adverse conditions on the five-cation simplex, including near faces.
    def objective(z):
        x, t = state(a, z)
        return stability(law, ORDER, a, x, t)

    Z = qmc.Sobol(6, scramble=True, rng=np.random.default_rng(3650)).random_base2(12)
    X = Z[:, :5] ** 4
    X /= X.sum(1, keepdims=True)
    vals = np.column_stack(
        [np.clip(np.log(X[:, :-1] / X[:, -1:]), -19.0, 19.0), Z[:, -1]]
    )
    start = np.array([objective(z) for z in vals])
    out = []
    bounds = [(-22.0, 22.0)] * 4 + [(0.0, 1.0)]
    for i in np.argsort(start)[:8]:
        sol = minimize(
            objective,
            vals[i],
            method="L-BFGS-B",
            bounds=bounds,
            options={"ftol": 1e-11},
        )
        x, t = state(a, sol.x)
        out.append([law.key, a, len(Z), i, start[i], int(sol.success), sol.fun, t, *x])
    return out


def scans(law):
    rows = []
    for i in IDX:
        q = DATA[i]
        x = np.array(q.x)

        def fun(t):
            return max(drives(q.s, q.a, law(q.s, q.a, x, t), t).values())

        temps = np.arange(400.0, 1550.1, 10.0)
        z = [fun(t) for t in temps]
        t, phase_id = phase(law, q.s, q.a, x)
        heat = (fun(t - 0.01) - fun(t + 0.01)) / 0.02
        curv = stability(law, q.s, q.a, x, t)
        rows.append(
            [
                law.key,
                i,
                phase_id,
                t,
                t - q.t,
                (np.diff(np.signbit(z)) != 0).sum(),
                heat,
                curv,
            ]
        )
    return rows


def main():
    choices = set(NAMES)
    for q in read("volume_select"):
        choices.add(q["law"])
    for q in read("volume_held"):
        choices.add(q["law"])
    jobs = [(BY_NAME[j], a) for j in sorted(choices) for a in ANIONS]
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        out = pool.map(probe, jobs, chunksize=1)
        save(
            "volume_limits",
            "law a starts index initial converged minimum T L N K R C",
            [v for r in out for v in r],
        )
        vals = pool.map(scans, CHECK, chunksize=1)
        save(
            "volume_scans",
            "law id solid T error roots slope curvature",
            [v for r in vals for v in r],
        )
        samples = [q for q in design() if q[0] == "joint"]
        out = pool.map(perturb, samples, chunksize=1)
    allrows = [v for rows, _ in out for v in rows]
    save("volume_stress", "law design low pressure group " + COLUMNS, allrows)
    save("volume_scenarios", "law design id error", [v for _, r in out for v in r])
    summary = []
    names = ("law design low pressure group " + COLUMNS).split()
    for k in ("larger", "transfer", "section_S5"):
        all_laws = []
        for v in STRESS:
            x = np.array(
                [
                    [
                        q[names.index(z)]
                        for z in (
                            "low",
                            "pressure",
                            "balanced",
                            "rms",
                            "peak",
                            "under10",
                        )
                    ]
                    for q in allrows
                    if q[0] == v.key and q[4] == k
                ]
            )
            all_laws.append(x)
            for j, z in enumerate(
                ("low", "pressure", "balanced", "rms", "peak", "under10")
            ):
                y = x[:, j]
                summary.append(
                    [
                        v.key,
                        k,
                        z,
                        len(y),
                        np.sum(x[:, 0] <= 0),
                        *(np.quantile(y, [0.0, 0.05, 0.5, 0.95, 1.0])),
                        np.sum(y < all_laws[0][:, j]),
                        np.sum(y > all_laws[0][:, j]),
                    ]
                )
    save(
        "volume_variation",
        "law group metric n unstable min q05 median q95 max smaller larger",
        summary,
    )


if __name__ == "__main__":
    main()
