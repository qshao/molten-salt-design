"""Temperature reduction and verified interval cover of the fixed-field Hessian."""

import numpy as np
from scipy.optimize import brentq
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from base28 import R, HERE, save
from path28 import axis, CENTRAL, ht, FLINAK
from fields28 import LOCAL, KE
from itertools import combinations
from enclose import SITES, DESCRIPTORS, profile, entropy
from junctions28 import energy
from assembly import SYSTEMS
from pathscores import MAIN


def constants():
    n = energy(4, "legacy")[1]

    def val(t):
        return (axis(t, CENTRAL)[0] + CENTRAL[0]) / (R * t)

    a, b = 550.0, 1360.0
    m = MAIN.crust("LNKC").model

    def hc(t):
        return (
            m.build(np.array([0.5, 0.0, 0.0, 0.5])).bulk(t)[0] / (R * t)
            - entropy(4, "legacy", "noise", "screen_axial")[0](0.5)[0] / R
        )

    slope = (val(a) - val(b)) / (1 / a - 1 / b)
    t0 = brentq(lambda t: (axis(t, CENTRAL)[1] + CENTRAL[0]) / R - slope, a, b)
    up = val(t0) - val(b) - (1 / t0 - 1 / b) * slope
    assert up < 0.077
    vertices = [
        [1 / (R * t), val(t) + y, hc(t) + n * y] for t in (a, b) for y in (0.0, 0.077)
    ]
    alpha, f = LOCAL["optical"]
    ids = SYSTEMS["LNKC"]
    e = [KE * alpha[k] * (f[i] - f[j]) ** 2 for i, j, k in combinations(ids, 3)]
    r = DESCRIPTORS["screen"]
    data = [
        *np.sqrt(ht.RAD[list(ids)]),
        *SITES["noise"][[0, 4]],
        r[4] / r[0],
        *profile(4)[0].coef[1:],
        *e,
        20 * FLINAK.motif[1],
        2.355 / R,
        *np.ravel(vertices),
    ]
    return np.asarray(data), t0, up, vertices


def compare(exe, data):
    from dataclasses import replace
    from path28 import fields

    rng = np.random.default_rng(28)
    pts = rng.uniform(0.06, 0.94, (192, 3))
    r, s, k = pts.T
    x = np.column_stack((s * r, (1 - s) * (1 - k), (1 - s) * k, s * (1 - r)))
    m = replace(MAIN, gate="fixed").crust("LNKC").model
    basis = m.build(x, True)
    response = subprocess.run(
        [str(exe), "debug"],
        input=" ".join(map(str, np.r_[data, pts.ravel()])),
        capture_output=True,
        text=True,
        check=True,
    )
    h = np.fromstring(response.stdout, sep=" ").reshape((-1, 4, 4, 4))
    V = np.eye(4)[:-1] - np.eye(4)[-1]
    a, b = 550.0, 1360.0

    def val(t):
        return (axis(t, CENTRAL)[0] + CENTRAL[0]) / (R * t)

    checks = []
    for t in (550.0, 632.0, 733.0, 862.296, 959.0, 1102.0, 1180.0, 1360.0):
        y = (1 / t - 1 / b) / (1 / a - 1 / b)
        q = (val(t) - val(a) * y - (1 - y) * val(b)) / 0.077
        assert -0.000001 <= q <= 1.0
        w = np.kron([y, 1 - y], [1 - q, q])
        e1 = V @ np.einsum("i,nijk->njk", w, h) @ V.T
        e2 = (
            V
            @ (
                (
                    np.einsum("i,injk->njk", fields(m, t)[0], basis.hess)
                    + basis.chain.calc(t)[2]
                )
                / (R * t)
            )
            @ V.T
        )
        err = abs(e1 - e2).max()
        assert err < 1.0e-5, err
        checks.append([t, len(x), q, err])
    save("simplex_cross", "T n ordinate max_error", checks)


def main():
    data, t0, up, v = constants()
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                str(HERE / "continuum.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        out = subprocess.run(
            [str(exe)], input=" ".join(map(str, data)), capture_output=True, text=True
        )
        if out.returncode:
            raise RuntimeError(out.stderr)
        compare(exe, data)
    cells = [list(map(int, z.split())) for z in out.stdout.splitlines()]
    save(
        "simplex_bound",
        "vertex invRT lk lc extremum upper leaves depth remaining",
        [[i, *row, t0, up, *cells[i], 0.45 - 0.373] for i, row in enumerate(v)],
    )


if __name__ == "__main__":
    main()
