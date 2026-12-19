"""Local curvature, heat and shell diagnostics. No continuum claim."""

import numpy as np
from itertools import combinations
from base30 import R, save, feed, X, EH, SPRING
from shell30 import Law, states, shell, correction, transfer
from bench30 import CASES, full
from gates30 import TEST, V, Y, FEED


def scan(case, sys, x, t, step=1.0e-5):
    # Columns map the last-component chart to mole fractions.
    z = np.eye(len(x))[:, :-1]
    z[-1, :] = -1
    ids = ["LNKC".index(k) for k in sys]
    model = case.crust(sys).model.m
    cp = (
        x @ model.cp("SP")
        + model.build(x).bulk(t)[2]
        + correction(case.law, full(x, sys), t, case.proj)[0][2]
    )

    def mu(y):
        return (
            model.build(y).partials(t)[0]
            + correction(case.law, full(y, sys), t, case.proj)[1][ids]
        )

    dg = np.column_stack(
        [(mu(x + step * d) - mu(x - step * d)) / (2 * step) for d in z.T]
    )
    ideal = R * t * z.T @ (z / x[:, None])
    b = np.linalg.inv(np.linalg.cholesky(ideal))
    h = b @ (z.T @ dg) @ b.T
    err = abs(h - h.T).max()
    return 1 + np.linalg.eigvalsh(0.5 * (h + h.T))[0], cp, err


def mesh():
    for k in ["LNK", "LKC", "LNC", "NKC", "LNKC"]:
        n = 10 if len(k) == 3 else 8
        for cuts in combinations(range(1, n), len(k) - 1):
            yield k, np.diff([0, *cuts, n]) / n
    for x in [V, Y, FEED, feed(0.10)]:
        yield "LNKC", x
    yield "LKC", X[[0, 2, 3]]


def profile():
    rows = []
    for key in [
        "shared",
        "cloud",
        "charge",
        "pair",
        "wall",
        "vector",
        "shared+charge+vib",
        "wall+shared+charge+vib",
    ]:
        for mode in ["balance", "random", "free"]:
            for tag, x in [("X", X), ("V", V), ("feed", FEED)]:
                t = 900.0 if tag == "feed" else TEST
                law = Law(key, 6, mode)
                n, p, f, e = shell(law, x, t, True)
                mean = p @ n
                variance = p @ ((n - mean) ** 2)
                kl = np.sum(p * np.log(p / shell(Law(key, 6, "random"), x, t, True)[1]))
                a = shell(law, x, t)[0]
                rows.append(
                    [
                        key,
                        mode,
                        tag,
                        *a,
                        kl,
                        abs(mean / 6 - f).max(),
                        mean[-1] / 6,
                        variance[-1] / (6 * f[-1] * (1 - f[-1])),
                        p[n[:, -1] >= 2].sum(),
                        p[n.max(1) == 6].sum(),
                    ]
                )
    save("shells", "key mode point G H Cp KL error Cs ratio twoCs pure", rows)


def bounds():
    rows = []
    for z in [4, 6, 8]:
        theta2 = (EH / R) ** 2 * (z * SPRING) / (3 * EH * 18.998403 * 1822.88849)
        n = states(z, False)[0]
        _, dq = transfer(n)
        for t in [550.0, 651.75, TEST, 900.0]:
            bound = R * np.ptp(theta2) ** 2 / (3840 * t**3)
            rows.append(
                [
                    z,
                    t,
                    np.sqrt(theta2.min()),
                    np.sqrt(theta2.max()),
                    bound,
                    abs(dq[n > 0]).max(),
                    abs((dq * n).sum(1)).max(),
                ]
            )
    save("bounds", "Z T minTheta maxTheta ceiling maxBond maxF", rows)


def main():
    profile()
    bounds()
    rows = []
    for case in CASES:
        print(case.name, flush=True)
        for sys, x in mesh():
            for t in [TEST, 732.5, 900.0, 1150.0]:
                rows.append([case.name, sys, *full(x, sys), t, *scan(case, sys, x, t)])
    save("stability", "case sys L N K C T eigen Cp skew", rows)
    brief = []
    for case in CASES:
        a = np.array([r[6:] for r in rows if r[0] == case.name])
        brief.append(
            [
                case.name,
                len(a),
                a[:, 1].min(),
                (a[:, 1] <= 0).sum(),
                a[:, 2].min(),
                a[:, 2].max(),
                a[:, 3].max(),
            ]
        )
    save("shape", "case n eigen unstable lowCp highCp skew", brief)


if __name__ == "__main__":
    main()
