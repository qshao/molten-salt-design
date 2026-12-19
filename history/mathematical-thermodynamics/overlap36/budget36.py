"""Inventory necessary conditions, including countably many ternary associates.

The ionic composition is fixed. All mass and energy units refer to neutral
formula units. One aggregate K per exact integer stoichiometry includes every
degeneracy. No cluster constants are chosen by solving these inequalities.
"""

from itertools import combinations
import numpy as np
from scipy.optimize import brentq
from ladder35 import save, R
from dual36 import IDS, METHODS, mixture, costs
from audit36 import DATA, ALL
from solids36 import trans


def caps(law, s, a, t, x):
    price = mixture(ALL[law], s, a, x, t)[0] + costs(s, a, t)
    if a == "Cl" and "C" in s:
        price[s.index("C")] += max(0.0, trans(t))
    return x * np.exp(-price / (R * t))


def size_floor(x, c):
    """Use all one- and two-component subsets of the three monomers.

    For k in the subset subset, summing y_k<=cap_k leaves a lower bound on
    consumption into clusters after accounting for the lost number of species.
    With n slots, at least 3-|subset| slots must go to the other components.
    """
    parts = []
    for n in (1, 2):
        for subset in combinations(range(3), n):
            J = list(subset)
            f = c[J].sum()
            excess = x[J].sum() - f
            if excess <= 0:
                continue
            max_clusters = min(x[j] for j in range(3) if j not in subset)
            # excess <= max_clusters * [m(1-f) + f -(3-n)]
            lower = (excess / max_clusters + (3 - n) - f) / (1 - f)
            parts.append((lower, J))
    m, subset = max(parts + [(3.0, [])])
    return m, subset


def inventory(x, c, t, regular=True):
    """Na,K,Rb. Bound an entire class with a geometric upper tail."""
    p = x[1]
    u, b, v = c
    A = 1 - u - v
    lam = v * np.exp(-2500 / (R * t)) / b if regular else 0.0
    if not (0 < min(c) <= max(c) < 1 and A > 0):
        return [A, lam, *([np.nan] * 9)]
    # For a cluster with exactly k potassium ions and size n, the
    # coefficient after eliminating unbound potassium is at most
    # 1 + A*(n-1) - A*k/p.
    gap = A / p - 1 + lam
    if gap <= 0:
        return [A, lam, gap, *([np.nan] * 8)]
    assert v > u
    top = 180
    m, k = np.indices((top, top)) + np.array([2, 1])[:, None, None]
    n = m + k
    weight = np.maximum(0.0, 1 + A * (n - 1) - A * k / p)
    # For exactly m=N+Rb, sum u^N v^Rb over N,Rb>=1
    z = weight * (u * v**m - v * u**m) / (v - u) * b ** (k - 1)
    # For n>top the count is <n^2, the positive weight <= n.
    # Upper-bound the remaining n^3 max(c)^(n-1) series by a geometric sum.
    q = max(c)
    assert (1 + 1 / (top + 1)) ** 3 * q < 1
    tail = (top + 1) ** 3 * q**top / (1 - (1 + 1 / (top + 1)) ** 3 * q)
    z0 = z[n <= top].sum()
    K = gap / (z0 + tail)
    vals = [
        gap / z[n <= s].sum() if z[n <= s].sum() > 0 else np.inf for s in (10, 12, 20)
    ]
    return [
        A,
        lam,
        gap,
        1 + 1 / p - 1 / A,
        z0,
        tail,
        *vals,
        K,
        R * t * np.log(K) / 1000.0,
    ]


def main():
    rows = []
    for i in IDS:
        q = DATA[i]
        x = np.asarray(q.x)
        for dt in [0.0, 10.0, 20.0, 40.0, 60.0]:
            for name in METHODS:
                t = q.t + dt
                c = caps(name, q.s, q.a, t, x)
                n, subset = size_floor(x, c)
                rows.append(
                    [
                        name,
                        i,
                        q.id,
                        t,
                        dt,
                        *x,
                        *c,
                        n,
                        int(np.ceil(n - 1e-9)),
                        "".join(q.s[j] for j in subset),
                    ]
                )
    save(
        "budget_sizes",
        "law id key T extra x1 x2 x3 cap1 cap2 cap3 threshold at_least subset",
        rows,
    )
    q = DATA[524]
    assert q.id == "NKRF"
    base = np.asarray(q.x)
    rows = []
    temps = []
    for name in METHODS:
        for dt in [0.0, 10.0, 20.0, 40.0]:
            t = q.t + dt
            for r in range(-2, 3):
                for k in range(-2, 3):
                    if abs(r + k) > 2:
                        continue
                    dx = np.array([r, k, -r - k]) * 0.005
                    x = base + dx
                    c = caps(name, q.s, q.a, t, x)
                    for regular in [False, True]:
                        rows.append(
                            [
                                name,
                                t,
                                dt,
                                max(abs(dx)),
                                *x,
                                *c,
                                int(regular),
                                *inventory(x, c, t, regular),
                            ]
                        )
        for m in [3, 4, 5, 6, 8, 10, 11, 12]:

            def gap(t):
                c = caps(name, q.s, q.a, t, base)
                return size_floor(base, c)[0] - m

            # For size 3, use the equivalent subset residual rather than
            # a threshold clipped to the lowest possible cluster size.
            def residual(t):
                c = caps(name, q.s, q.a, t, base)
                return max(
                    base[[0, 2]].sum()
                    - c[[0, 2]].sum()
                    - base[1] * max(0.0, (m - 1) * (1 - c[[0, 2]].sum())),
                    base[2] - c[2] - base[1] * max(0.0, m - 2 - (m - 1) * c[2]),
                )

            t = brentq(residual, 840.0, 1040.0)
            assert residual(t - 0.01) > 0
            temps.append(
                [name, m, t - 0.01, t - 0.01 - q.t, residual(t - 0.01), gap(t - 0.01)]
            )
    save("budget_temperatures", "law size T excess residual gap", temps)
    save(
        "budget_strength",
        "law T extra step Na K Rb cap_N cap_K cap_R regular A lambda gap n_threshold sum tail K10 K12 K20 Kinf minus_dG_kJ",
        rows,
    )


if __name__ == "__main__":
    main()
