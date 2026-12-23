"""Strict curvature test for both branches of the two NaF mixtures."""

from itertools import combinations
import numpy as np
from numpy.polynomial import Polynomial as P
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import linprog, brentq
from analysis import R, LIQUIDS, OUT, l
from bounds import minimum


def stationary(poly, a=0.0, b=1.0):
    return [z.real for z in poly.roots() if abs(z.imag) < 1.0e-9 and a < z.real < b]


def lower(poly):
    return min(poly(t) for t in [0.0, 1.0, *stationary(poly.deriv())])


def capacity(k, i, strain):
    if k not in ("NC-F", "NR-F"):
        raise ValueError(
            "The polynomial temperature envelope is implemented for NaF-CsF and NaF-RbF."
        )
    # y refers to the crystallizing component on this branch.
    p = LIQUIDS[k]
    y = P([0.0, 1.0])
    x = 1 - y if i else y
    H = P(p["H"])(x)
    if strain:
        H += p["strain"] * x * (1 - x) * (x - p["x_e"]) ** 2
    S = P(p["S"])(x)
    a, _, d, e, g = l.DATA["fusion"][p["salts"][i]]
    assert -2 * d + max(4 * g / T**3 for T in [600, 1300]) < 0
    heat = min(a - d * T * T - e * T + 2 * g / T for T in [600, 1300]) + lower(
        H + (1 - y) * H.deriv()
    )
    assert heat > 0
    residual = [(1 - y) * (H.deriv(2) / T - S.deriv(2)) / R for T in (600.0, 1300.0)]
    gamma = min(lower(1 + y * f) for f in residual)
    assert gamma > 0
    switch = stationary(H.deriv(2))

    def integral(a, b):
        nodes = [a, *sorted(t for t in switch if a < t < b), b]
        total = np.log(b / a)
        for left, right in zip(nodes, nodes[1:]):
            F = min(residual, key=lambda f: f((left + right) / 2)).integ()
            total += F(right) - F(left)
        check = quad(
            lambda t: 1 / t + min(f(t) for f in residual),
            a,
            b,
            points=nodes[1:-1],
            epsabs=1e-13,
        )[0]
        assert abs(check - total) < 1.0e-11
        return total

    return integral, gamma, heat


def criterion(a, b, K):
    """Test finite intervals with the end conditions imposed on S1."""
    a, b, K = map(lambda x: np.asarray(x, dtype=float), (a, b, K))
    if (
        a.ndim != 1
        or a.size < 2
        or a.shape != b.shape
        or a.shape != K.shape
        or not np.isfinite([a, b, K]).all()
        or np.any(a > b)
        or np.any(np.diff(K) <= 0)
        or any((a[0], b[0], a[-1], b[-1]))
    ):
        raise ValueError(
            "Require ordered nonempty intervals, distinct nodes and fixed zero endpoints."
        )
    pairs = list(combinations(range(len(a)), 2))
    margin, i, j = min(((K[j] - K[i]) - (a[i] - b[j]), i, j) for i, j in pairs)
    if margin <= 0:
        return margin, i, j, None
    eps = min(
        0.5, min(((K[j] - K[i]) - (a[i] - b[j])) / (K[j] - K[i]) for i, j in pairs) / 2
    )
    drops = np.diff(K) * (1 - eps)
    v = np.zeros(len(a))
    for m in range(1, len(a)):
        v[m] = min(b[m], max(a[m], v[m - 1]))
    tv = sum(abs(np.diff(v)))
    for m in range(len(a) - 2, -1, -1):
        v[m] = min(v[m], v[m + 1] + drops[m])
    assert (a <= v + 1e-11).all() and (b >= v - 1e-11).all()
    assert (np.diff(v) > -np.diff(K)).all()
    assert abs(sum(abs(np.diff(v))) - tv) < 1e-10
    return margin, i, j, v


def check_examples():
    # Independent LP maximizes the fraction of each drop that remains unused.
    # Synthetic cases include an active backward step and exact equality.
    rng = np.random.default_rng(9670)
    examples = [
        ([0, 0.6, -0.2, 0.0], [0, 0.8, 0.7, 0], [0, 1, 2, 2.25]),
        ([0, 1, 0], [0, 1, 0], [0, 1, 2]),
    ]
    for n in range(4, 11):
        for _ in range(32):
            u = rng.uniform(-1.0, 1.0, size=(2, n))
            u[:, [0, -1]] = 0.0
            examples.append(
                (
                    u.min(axis=0),
                    u.max(axis=0),
                    np.r_[0, np.cumsum(rng.uniform(0.05, 1, n - 1))],
                )
            )
    passed = 0
    for left, right, K in examples:
        a, b, K = map(np.array, (left, right, K))
        n = len(a)
        margin, _, _, v = criterion(a, b, K)
        steps = np.diff(np.eye(n), axis=0)
        lp = linprog(
            np.r_[np.zeros(n), -1.0],
            np.c_[-steps, np.diff(K)],
            np.diff(K),
            bounds=list(zip(a, b)) + [(None, None)],
        )
        assert lp.success and (margin > 0) == (-lp.fun > 1.0e-9)
        if v is not None:
            # LP for the unconstrained minimum, independent of the backward construction.
            mat = np.vstack([np.c_[sign * steps, -np.eye(n - 1)] for sign in [-1, 1]])
            tv = linprog(
                np.r_[np.zeros(n), np.ones(n - 1)],
                mat,
                np.zeros(2 * n - 2),
                bounds=list(zip(a, b)) + [(0, None)] * (n - 1),
            )
            assert tv.success and abs(tv.fun - sum(abs(np.diff(v)))) < 1.0e-8
            passed += 1
    print(
        "Strict stability test against independent LP",
        len(examples),
        "examples,",
        passed,
        "feasible",
    )


if __name__ == "__main__":
    check_examples()
    primary = pd.read_csv(OUT / "primary_states.csv", dtype={"id": str})
    extra = pd.read_csv(OUT / "ledger.csv", dtype={"id": str}).query(
        "archive_role=='additional'"
    )
    report = []
    for k in ("NR-F", "NC-F"):
        options = (
            ["plotted"]
            if k == "NR-F"
            else [
                "plotted",
                "common",
                "no strain",
                "expanded",
                "expanded plotted",
                "omit 57",
                "omit 68",
                "omit 55",
                "omit 69",
            ]
        )
        for name in options:
            frame = primary[primary.system == k][["id", "x", "observed"]].copy()
            if "plotted" not in name:
                frame.loc[frame.id.isin(["57", "69"]), "x"] = 0.4
            if name.startswith("omit"):
                frame = frame[frame.id != name.split()[1]]
            if name.startswith("expanded"):
                frame = pd.concat([frame, extra[frame.columns]], ignore_index=True)
            strain = name != "no strain"
            for i in (0, 1):
                integral, gamma, heat = capacity(k, i, strain)

                def run(tol, margin_only=False):
                    M, r = minimum(k, i, frame, tol, strain)
                    assert M is not None
                    y, a, b, p = [
                        np.array([z[col] for z in r])
                        for col in ("y", "lo", "hi", "path")
                    ]
                    K = np.r_[
                        0.0, np.cumsum([integral(u, v) for u, v in zip(y, y[1:])])
                    ]
                    if margin_only:
                        return min(
                            (K[h] - K[j]) - (a[j] - b[h])
                            for j, h in combinations(range(len(K)), 2)
                        )
                    margin, j, h, v = criterion(a, b, K)
                    if v is not None:
                        assert abs(sum(abs(np.diff(v))) - 2 * M) < 1e-10
                    return dict(
                        system=k,
                        case=name,
                        n=len(frame),
                        salt=r[0]["salt"],
                        tol=tol,
                        margin=margin,
                        left=r[j]["id"],
                        right=r[h]["id"],
                        M=M,
                        projected_turns=np.count_nonzero(
                            np.diff(np.sign(np.diff(p)[abs(np.diff(p)) > 1e-10]))
                        ),
                        reference_gamma_min=gamma,
                        heat_lower_J_mol=heat,
                        adjustment=None if v is None else max(abs(v - p)),
                    )

                tols = {
                    "plotted": [20, 22, 23.48, 24, 25, 26, 27, 28, 30],
                    "common": [24, 25, 26, 27],
                    "no strain": [24],
                    "expanded": [24, 28.32, 28.37, 28.38, 29, 30],
                }.get(name.split(" plotted")[0], [24])
                for tol in tols:
                    report.append(run(tol))
                if name.startswith("expanded") and i == 0:
                    # Solve the zero of the smallest margin without constructing a path at equality.
                    critical = brentq(
                        lambda t: run(t, margin_only=True), 24, 40, xtol=1e-12
                    )
                    assert abs(critical - 28.37641846038) < 1.0e-10
                    print(name, "infimum of tolerance", critical)
    pd.DataFrame(report).to_csv(OUT / "stability.csv", index=False)
