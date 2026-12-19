"""Scan discrete solid entropy losses referenced to the pure KF/RbF melt scale."""

import numpy as np
from equilibrium import R, DATA, MODEL, highT, save, onset, states
from solids36 import STANDARD
from rubidium36 import FUSION
from audit39 import score

TM = (STANDARD["KF"][0] + FUSION["F"][0]) / 2


def run():
    rows = []
    for n, ratio in [(1, r) for r in [1, 4 / 3, 1.5, 2, 3, 4]] + [(2, 1.5)]:
        slope = 4 * R * np.log(ratio)

        def W(t):
            return 2500 + slope * (t - TM)

        if n == 2:
            W = "collective"
        errors = []
        for i in [*range(450, 459), 508]:
            q = DATA[i]
            errors.append(highT(q.s, q.a, np.array(q.x), W)[0] - q.t)
        col = score("binary", errors)
        for i in [523, 524]:
            q = DATA[i]
            b = np.array(q.x)
            hi, tag = highT(q.s, q.a, b, W)
            lo, x, p, g = onset(i, W)

            def drive(t):
                return max(
                    d for d, y in states(q.s, q.a, MODEL(q.s, q.a, b, t), t, W).values()
                )

            signs = np.array([drive(t) > 0 for t in np.arange(450, 1551, 10)])
            assert sum(signs[1:] != signs[:-1]) == 1
            if n == 1:
                assert min(2 * R * t - W(t) for t in [450, 1550]) > 0
            else:
                assert TM == 1098
                for t in [450, 1550]:
                    c = 16 * R * np.log(1.5) * (t - TM)
                    # Minimize the exact curvature times y(1-y) on [0,1/4].
                    z = [0, 0.25]
                    v = (2 * c - 5000) / (24 * c)
                    if 0 < v < 0.25:
                        z.append(v)
                    assert (
                        min(R * t - 5000 * q + 2 * c * q * (1 - 6 * q) for q in z) > 0
                    )
            rows.append(
                dict(
                    power=n,
                    ratio=ratio,
                    id=i,
                    slope=slope,
                    H_ex_mid=(2500 - slope * TM) / 4,
                    S_ex_mid=-slope / 4,
                    S_mix_mid=R * np.log(2) - slope / 4,
                    solidus=lo,
                    liquidus=hi,
                    err_lo=lo - q.t,
                    err_hi=hi - q.t,
                    **col,
                )
            )
    save("entropy", rows)


if __name__ == "__main__":
    run()
