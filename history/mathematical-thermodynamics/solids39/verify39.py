"""Independent checks on support, geometry, chemical-potential references and scoring."""

import csv
import numpy as np
from scipy.special import xlogy
from equilibrium import (
    DATA,
    OUT,
    MODEL,
    R,
    drives,
    OPS,
    base_H,
    correction,
    tangent,
    save,
)


def data(k):
    with (OUT / (k + ".csv")).open() as f:
        return list(csv.DictReader(f))


def vec(x):
    return np.array(list(map(float, x.split("/"))))


def run():
    floor = data("floor")
    assert len(floor) == 391 and sum(int(r["over10"]) for r in floor) == 51
    assert sum(abs(float(r["error"])) < 10 for r in floor) == 245
    assert len(data("events")) == 19
    for r in data("events"):
        q = DATA[int(r["id"])]
        m = np.array([vec(y) for y in r["compositions"].split()])
        assert np.max(abs(vec(r["amounts"]) @ m - q.x)) < 1e-8
        assert min(vec(r["amounts"])) >= 0 and float(r["range_K"]) > 0
    for r in data("paths"):
        x = vec(r["liquid"])
        y = vec(r["mixed"])
        balance = (
            float(r["f_liq"]) * x
            + float(r["f_mixed"]) * y
            + np.array([float(r["f_NaF"]), 0, 0])
        )
        assert max(abs(balance - DATA[524].x)) < 1.0e-8
        t = float(r["T"])
        d = drives("NKR", "F", MODEL("NKR", "F", x, t), t)
        # Verify the solid solution's actual Gibbs energy against the returned tangent.
        g = R * t * xlogy(y, y).sum() + 24770 * y[0] + 2500 * y[2] * (1 - y[2])
        assert abs(g - y @ np.array([d[k] for k in "NKR"])) < 1.0e-4
        if r["model"] == "joint":
            assert y[0] / (1 - y[2]) <= 0.050001
    for r in data("intervals"):
        p = next(
            k for k in data("planes") if k["id"] == r["id"] and k["tol"] == r["tol"]
        )
        for v in np.linspace(float(r["left"]), float(r["right"]), 13):
            z = np.r_[1 - v, v]
            h = (
                z @ np.array([float(p["K"]), float(p["Rb"])])
                + R * (703.15 - float(p["hot"])) * xlogy(z, z).sum()
            )
            assert h >= float(r["floor"]) - 1.0e-8
    checks = []
    rng = np.random.default_rng(39)
    for s in ["NKR", "LKR", "LNR"]:
        for t in [650, 675, 703.15, 723.15, 800, 890, 900, 955, 1000]:
            low = 1e6
            for x in rng.dirichlet([0.6] * 3, 80):
                H = base_H(s, "F", x, t, "V12") + correction(s, "F", x, OPS)[2]
                D = tangent(x)
                low = min(low, 1 + np.linalg.eigvalsh(D.T @ H @ D)[0])
            assert low > 0
            checks.append(dict(s=s, T=t, n=80, min_curvature=low))
    save("curvature", checks)
    print("Phase, mass, curvature, interval and ledger checks passed")


if __name__ == "__main__":
    run()
