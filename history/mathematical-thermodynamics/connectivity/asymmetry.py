"""Interval elimination of each unknown equimolar H. No thermal law or fitted asymmetry."""

from itertools import combinations
import numpy as np
from compare import DATA, save


def observations():
    obs = {}
    for label, (x, t, y, b) in DATA.items():
        if label == "liquidus":
            continue
        obs[label] = np.array([x, y, b]).T[np.isfinite(b)]
    return obs


def bounds(groups, scale=1.0):
    low, high = -1.0, 1.0
    for x, y, b in (v.T for v in groups):
        l = (y - scale * b) / (4 * x * (1 - x))
        r = (y + scale * b) / (4 * x * (1 - x))
        # l_i(1-a d_i) <= r_j(1-a d_j)
        d = 2 * x - 1
        v = l[:, None] - r[None, :]
        q = (l * d)[:, None] - (r * d)[None, :]
        if np.any((q == 0) & (v > 0)):
            return np.inf, -np.inf
        low = max(low, np.max(v[q > 0] / q[q > 0], initial=-np.inf))
        high = min(high, np.min(v[q < 0] / q[q < 0], initial=np.inf))
    return low, high


def minimum(groups):
    lo, hi = 0.0, 1.0
    while maxgap(groups, hi) > 0:
        hi *= 2
    for _ in range(55):
        mid = (lo + hi) / 2
        if maxgap(groups, mid) > 0:
            lo = mid
        else:
            hi = mid
    return hi


def maxgap(groups, s):
    l, h = bounds(groups, s)
    return l - h


def run():
    obs = observations()
    table = []
    for n in range(1, len(obs) + 1):
        for group in combinations(obs, n):
            a = [obs[k] for k in group]
            lo, hi = bounds(a)
            table.append(["+".join(group), lo, hi, lo <= hi, minimum(a)])
    save("asymmetry", "included lower upper feasible minimum_scale", table)
    rows = []
    for key in obs:
        for i, r in enumerate(obs[key]):
            subset = [np.delete(data, i, axis=0) if k == key else data for k, data in obs.items()]
            lo, hi = bounds(subset)
            rows.append([key, r[0], lo, hi, lo <= hi, minimum(subset)])
    save("leave_one_out", "removed_set xLi lower upper feasible minimum_scale", rows)


def sensitivity():
    obs = observations()
    rows = []
    for mult in (1.0, 1.25, 1.4, 1.5, 2.0):
        for group in ("H1121", "hot", "all"):
            gs = (
                [obs["H1121"]]
                if group == "H1121"
                else list(obs.values())[1:]
                if group == "hot"
                else list(obs.values())
            )
            lo, hi = bounds(gs, mult)
            rows.append([mult, group, lo, hi, lo <= hi])
    save("scale", "scale set lower upper feasible", rows)

    # Smallest extra tolerance on the single observation that resolves the conflict.
    def ok(s):
        m = obs["H1121"].copy()
        m[np.isclose(m[:, 0], 0.0971), 2] *= s
        return maxgap([m, *list(obs.values())[1:]], 1.0) <= 0

    lo, hi = 1.0, 3.0
    assert not ok(lo) and ok(hi)
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        if ok(mid):
            hi = mid
        else:
            lo = mid
    print("Only at x=0.0971 scale and extra J/mol", hi, (hi - 1) * 850)
    # A common shift in units of the 1121 K standard uncertainty, with residual scales retained.
    rows = []
    for e in (-1.0, -0.5, 0.0, 0.5, 1.0):
        a = obs["H1121"].copy()
        a[:, 1] += e * a[:, 2]
        l, h = bounds([a, *list(obs.values())[1:]])
        rows.append([e, l, h, l <= h])
    save("calibration", "shift_scales lower upper feasible", rows)


if __name__ == "__main__":
    run()
    sensitivity()
