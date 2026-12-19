"""Bounds for the actual nine-temperature weighted slope using the entropy budget."""

import numpy as np
from base import R, T, A, BASE, CP, SE, TB, H0, GB, HOT, D1, D2, save
from induction import envelope

WT = -np.cumsum(A)[:-1]
CLO = 1 / TB - 1 / T[:-1]
CHI = 1 / TB - 1 / T[1:]
assert min(WT) > 0 and abs(WT @ np.diff(T) - 1) < 1e-12


def segments():
    # Each unit of variance density at cost c removes c from the entropy budget.
    # Sort all infinitesimal items by marginal cost per unit of observed heat.
    breaks = np.unique(np.r_[CLO / WT, CHI / WT])
    mid = (breaks[:-1] + breaks[1:]) / 2
    active = (mid[:, None] * WT > CLO) & (mid[:, None] * WT < CHI)
    y = active @ WT**2
    keep = y > 0
    a, b, y = breaks[:-1][keep], breaks[1:][keep], y[keep]
    return (
        a,
        b,
        y,
        np.r_[0.0, np.cumsum(y * (b - a))],
        np.r_[0.0, np.cumsum(y * (b * b - a * a) / 2)],
    )


A0, A1, Y, VALUE, COST = segments()
assert np.isclose(VALUE[-1], -A @ (1 / T), rtol=1e-12, atol=1e-17)


def max_slope(s, K):
    # s is remaining entropy, K is the variance cap. Negative s is infeasible.
    d = np.minimum(np.maximum(s, 0) / K, COST[-1])
    j = np.searchsorted(COST[1:], d, side="left")
    cut = np.sqrt(A0[j] ** 2 + 2 * (d - COST[j]) / Y[j])
    val = K * (VALUE[j] + Y[j] * (cut - A0[j]))
    return np.where(s >= 0.0, val, -np.inf)


def bound(theta, dh, hot, n=2048):
    cos = np.cos(np.radians(theta))
    k = envelope(3.55, cos) / (4 * R)
    u = 1.5 * 2.05 / 3.55
    l = hot * 184
    r = -H0 - dh - l
    target = (GB - H0 - dh) / TB
    left = np.maximum(
        2 * r / (u + np.sqrt(u**2 + 4 * k * r / 1360)), np.sqrt(hot * 1176 * 1360 / k)
    )
    right = r / u
    # For each energy interval bound K and the high-temperature contribution
    # separately. D'=r-uE declines and K increases. Upper bound by taking
    # the two endpoint extrema independently. A feasible point in the relaxed
    # test gives a lower bound on its supremum, never on a real shell response.
    e = np.linspace(left, right, n + 1)
    d = r - u * e
    K = k * e * e
    cost = target - l / 1176 + (l * l + d * d) / (2 * K)
    lower = np.max(max_slope(d / 1360 - cost, K), axis=0)
    upper = np.max(max_slope(d[:-1] / 1360 - cost[1:], K[1:]), axis=0)
    return np.where(left <= right, lower, -np.inf), np.where(left <= right, upper, -np.inf)


def run():
    rows = []
    ii, jj = np.indices((21, 21)).reshape(2, -1)
    dh = (ii - 10) / 10 * D1
    hot = HOT + ((jj - 10) / 10 * D2 - dh) / 184
    for theta in (90, 75, 60, 50, 45, 30, 0):
        low, high = bound(theta, dh, hot)
        for i, j, l, h in zip(ii, jj, low, high):
            assert l <= h + 1e-11
            rows.append(
                [theta, i, j, l, h, h + BASE, int(h >= CP - BASE - SE), int(h >= CP - BASE)]
            )
        print(
            theta,
            low[220],
            high[220],
            np.max(high),
            sum(high >= CP - BASE - SE),
            sum(high >= CP - BASE),
            sum(np.isfinite(high)),
        )
    save(
        "direct_bounds", "theta i j relaxed_lower upper upper_total allows_low allows_center", rows
    )
    save("direct_cost", "Tlow Thigh weight cost_low cost_high", zip(T[:-1], T[1:], WT, CLO, CHI))


if __name__ == "__main__":
    run()
