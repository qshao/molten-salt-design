"""Permutation relaxation for any fixed zero-sum shell spectrum."""

import numpy as np
from scipy.special import logsumexp
from base import R, save, HOT, COLD, DS, GB, H0, D1, D2, TB
from induction import envelope
from budget import inputs


def spectrum(d, c, upper=True):
    """Two-point majorant per Li count for all positive exponential moments."""
    from math import comb

    out = []
    for n in range(d + 1):
        k = min(n, d - n)
        m = k * (d - k) / (d - 1)
        top = k * (1 + (k - 1) * c)
        if top <= m + 1e-13 or not upper:
            out.append((n, m, comb(d, n)))
            continue
        p = lambda j: comb(k, j) / comb(d, j)
        norm = comb(d, 2) * (1 - 1 / (d - 1)) * (c + 1 / (d - 1))
        v = min(m * (top - m), 4 * (p(2) - 2 * p(3) + p(4)) * norm)
        a = max(0, m - v / (top - m))
        w = (m - a) / (top - a)
        out.extend([(n, a, (1 - w) * comb(d, n)), (n, top, w * comb(d, n))])
    return np.array(out).T


def bounds(bar, c, values):
    q = 1.5 / bar
    out = []
    for upper in [False, True]:
        rows = []
        for d in range(2, 7):
            n, y, g = spectrum(d, c, upper)
            if upper:
                r = np.log(g) + n * np.log(q) + (d - n) * np.log1p(-q)
                rows.append(logsumexp(r[:, None] + values * y[:, None], axis=0))
            else:
                a = np.zeros_like(values) - 0.12
                v = np.log(g)[:, None] + values * y[:, None]
                for it in range(24):
                    z = v + n[:, None] * a
                    f = logsumexp(z, axis=0)
                    prob = np.exp(z - f)
                    l = n @ prob
                    a += np.clip((d * q - l) / ((n * n) @ prob - l * l), -0.5, 0.5)
                assert abs(l - d * q).max() < 1.0e-9
                rows.append(f - a * d * q + d * (q * np.log(q) + (1 - q) * np.log(1 - q)))
        mix = [
            ((j - bar) * rows[i - 2] + (bar - i) * rows[j - 2]) / (j - i)
            for i in [2, 3]
            for j in [4, 5, 6]
        ]
        out.append((np.max if upper else np.min)(mix, axis=0))
    return np.array(out) * R


def enhanced(theta, dh, hot, cold, n=4096):
    """Joint upper bound over energy bins, including the permutation constraint."""
    from raw_bound import max_slope

    bar, u, M, t, tb, gb = inputs("K")
    c = np.cos(np.deg2rad(theta))
    l = hot * 184.0
    q = cold * 199.0
    k = envelope(bar, c) / (4 * R)
    r = M - dh - l
    aim = (gb + M - dh) / tb
    grid = np.linspace(100.0, 5500.0, n + 1)
    eg = grid[:, None]
    lo, hi = bounds(bar, c, grid / (R * tb))
    first = bounds(bar, c, grid / (R * 1360.0))[0] - u * grid / 1360.0
    lower = lo[:-1, None]
    upper = hi[1:, None]
    gain = first[:-1, None]
    dl = r - u * eg[:-1]
    dr = r - u * eg[1:]
    K = k * eg[1:] ** 2
    # Test bins against -G/Tb and against the two enthalpies,
    # using monotonicity of positive quantities (right or left endpoints).
    yes = (
        (lower <= -gb / tb)
        & (upper >= -gb / tb)
        & (dl >= 0)
        & (dr <= K / 1360.0)
        & (l <= K * (1 / t - 1 / 1360.0))
    )
    # With dH/db >= -K and fixed gain D', the largest possible
    # integrated gain up to 1/1360 is D'/1360-D'^2/(2K).
    d = np.minimum(dl, K / 1360.0)
    yes &= d / 1360.0 - d * d / (2 * K) >= gain
    s = d / 1360.0 - np.maximum(gain, np.maximum(dr, 0.0) ** 2 / (2 * K)) + l / t - l * l / (2 * K)
    direct = max_slope(s - aim, K)
    peak = np.max(np.where(yes, direct, -np.inf), axis=0)
    s -= q * (1 / tb - 1 / 884.0) + q * q / (2 * K)
    valid = yes & (q <= K * (1 / 884.0 - 1 / 1083.0))
    return (
        np.max(np.where(valid, s, -np.inf), axis=0),
        peak,
        np.min(np.where(valid, eg[:-1], np.inf), axis=0),
        np.max(np.where(valid, eg[1:], -np.inf), axis=0),
    )


def run():
    from base import CP, SE, BASE

    i, j = np.indices((21, 21)).reshape(2, -1)
    dh = (i - 10) / 10 * D1
    hot = HOT + ((j - 10) / 10 * D2 - dh) / 184
    rows = []
    for theta in (90, 75, 60, 55, 50, 48, 45, 40, 30, 0):
        for cold in (0.0, COLD - DS, COLD):
            upper, peak, l, h = enhanced(theta, dh, hot, cold)
            ok = upper >= (GB - H0 - dh) / TB
            row = [
                theta,
                cold,
                upper[220],
                peak[220],
                l[220],
                h[220],
                sum(ok),
                sum(peak >= CP - BASE - SE),
                sum(peak >= CP - BASE),
            ]
            rows.append(row)
            if cold == COLD:
                print(theta, np.round(row[2:], 4))
    save(
        "symmetry",
        "theta cold entropy_max direct_max_excess Emin Emax feasible raw_low raw_mid",
        rows,
    )


if __name__ == "__main__":
    run()
