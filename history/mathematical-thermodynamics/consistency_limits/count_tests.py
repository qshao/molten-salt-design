"""Sensitivity of directional screening to the path size distribution."""

from dataclasses import replace
import numpy as np
from base27 import save, CENTRAL, CENTER, PARAMS, LK
from cages import GATES, factors
from cage_scores import residual, predict
from shape_tests import binary, turns
from phase import markers, edge
from tail import grades
from motif_check import line, combined
from reevaluate import summarize, HEAD, screen

OPTIONS = ["path", "center", "frozen", "shared", *[f"only{k}" for k in range(6, 14)]]


def check():
    rows = []
    env = []
    pairs = []
    xx, yy = markers()[1]
    x = edge(np.arange(1, 100) / 100.0, LK)
    for sampling in OPTIONS:
        for t in [732.9, 783.15, 900.0, 1121.0, 1176.0, 1360.0]:
            n, q = factors(t, sampling)
            mu = n @ q[0]
            env.append(
                [
                    sampling,
                    t,
                    n.min(),
                    n.max(),
                    mu,
                    np.sqrt((n - mu) ** 2 @ q[0]),
                    *(q[1:] @ n),
                ]
            )
        for k in ("trace", "dipole"):
            m = replace(GATES[k], sampling=sampling)
            _, _, h, ass = predict(m, "flat")
            g, v = residual(m)
            y = combined(g, ass, h)
            ph = line(edge(xx, LK), "flat", PARAMS, m) - yy
            shapes = np.array(
                [binary(x, u, m, CENTRAL) for u in np.linspace(732.9, 1360.0, 65)]
            )
            c = np.pad(shapes, [(0, 0), (0, 0), (1, 1)])
            length = np.diff(c[:, 0, :], n=2, axis=-1).min() * 1.0e4
            flags = np.sum(turns(c) != 1, axis=0)
            rows.append(
                [
                    k,
                    sampling,
                    *summarize(y),
                    *grades(v)[CENTER, :2],
                    *grades(ph)[CENTER, :2],
                    length,
                    *flags,
                ]
            )
            pairs.append([k, sampling, screen(y)])
    save("count_env", "sampling T nmin nmax mean sd dmean ddmean", env)
    save(
        "count_stress",
        "gate sampling " + HEAD + " J_rms J_max K_rms K_max Hxx H_multi C_multi",
        rows,
    )
    crossed = []
    for k in ("trace", "dipole"):
        z = np.array([r for key, s, r in pairs if key == k])
        for label, v in [
            ("weighted+center+frozen", z[:3]),
            ("plus shared", z[:4]),
            ("all", z),
            ("only8-10", z[6:9]),
        ]:
            crossed.append([k, label, len(v), sum(v.all(axis=0)), sum(v.any(axis=0))])
    save("count_cross", "gate case n all_pass any_pass", crossed)


if __name__ == "__main__":
    check()
