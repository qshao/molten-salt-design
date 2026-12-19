"""Test transfer of an all-solid face between two feeds with different events."""

from fractions import Fraction as F
from itertools import combinations
import numpy as np
from scipy.optimize import brentq

from context40 import DATA, R, OUT, drives, fmt, save, states
from solids36 import HENRY

S = "LNR"
HAL = "F"
FEEDS = (515, 516, 518, 522)
LO, HI = 689.15, 730.15
PEN = HENRY["LN"][1]
assert HENRY["LN"] == ("L", 18895.0, 0.085)


def plane(t, compound_shift=0.0, pen=PEN):
    # Pure R, line compound LR and ideal Na solid with L solute.
    zero = drives(S, HAL, np.zeros(3), t)
    delta = zero["L"] + zero["R"] - 2 * zero["LR"] + 2 * compound_shift
    u = np.exp((delta - pen) / (R * t))
    v = R * t * np.log1p(-u)
    mu = np.array([delta, v, 0]) - np.array([zero[c] for c in S])
    y = np.array([[0.0, 0.0, 1.0], [0.5, 0.0, 0.5], [u, 1 - u, 0.0]])
    return mu, y, delta, u


def amounts(x, u):
    li, n, r = x
    return np.array([r - li + n * u / (1 - u), 2 * (li - n * u / (1 - u)), n / (1 - u)])


def radius(x, u):
    # Largest TV (move mass among salt fractions) ball within the triangle.
    # Each phase fraction is a linear functional on compositions.
    w = amounts(x, u)
    A = np.array([amounts(v, u) for v in np.eye(3)])
    return w / np.ptp(A, axis=0)


def verify():
    rows = []
    for t in [LO, HI, 699.15, 709.15, 709.65, 710.15, 720.15]:
        s, y, d, u = plane(t)
        st = states(S, HAL, s, t)
        assert set(st) == {"L", "N", "R", "LR", "LN"}
        assert abs(max(v for v, _ in st.values())) < 1e-7
        for k, a in zip(("R", "LR", "LN"), y):
            assert max(abs(st[k][1] - a)) < 1e-10 and abs(st[k][0]) < 1e-7
        for i in FEEDS:
            x = np.array(DATA[i].x)
            w = amounts(x, u)
            assert min(w) > 0 and max(abs(w @ y - x)) < 1e-12
            assert abs(w.sum() - 1) < 1e-13
            rows.append(
                dict(
                    id=i,
                    T_K=t,
                    Li_rel_Jmol=d,
                    Na_rel_Jmol=s[1] + drives(S, HAL, np.zeros(3), t)["N"],
                    Li_in_Na=u,
                    R=w[0],
                    LR=w[1],
                    LN=w[2],
                    margin_pp=100 * min(radius(x, u)),
                    support=fmt(s),
                )
            )
    return rows


def pairs():
    for p, q in combinations(FEEDS, 2):
        i, j = sorted([p, q], key=lambda k: DATA[k].t)
        a, b = DATA[i], DATA[j]
        t = (a.t + b.t) / 2
        mu, y, d, u = plane(t)
        lo, hi = amounts(a.x, u), amounts(b.x, u)
        assert min(hi) > 0 and min(lo) > 0
        f = min(hi / lo)
        rem = hi - f * lo
        assert f > 0 and min(rem) > -1e-12
        assert np.max(abs(f * np.array(a.x) + rem @ y - np.array(b.x))) < 1e-12
        assert abs(f + sum(rem) - 1) < 1e-12
        # Arbitrary trial mixture with feed a replaces this fraction of b.
        yield dict(
            first=i,
            second=j,
            midpoint_K=t,
            required_floor_K=(b.t - a.t) / 2,
            strict10_excluded=int((b.t - a.t) >= 20),
            transfer_fraction=f,
            remaining_R=rem[0],
            remaining_LR=rem[1],
            remaining_LN=rem[2],
            margin_pp_i=100 * min(radius(a.x, u)),
            margin_pp_j=100 * min(radius(b.x, u)),
        )


def intervals():
    # Enclose delta and u with rational operations, including log via atanh.
    # Expanded pure-liquid minus pure-solid functions, using the published
    # coefficients interpreted as decimal values. T in kelvin.
    def log_bounds(x, n=40):
        assert x > 0

        def series(q):
            z = (q - 1) / (q + 1)
            assert 0 <= z <= F(1, 3)
            s = 2 * sum(z ** (2 * i + 1) / (2 * i + 1) for i in range(n))
            h = 2 * z ** (2 * n + 1) / ((2 * n + 1) * (1 - z * z))
            return s, s + h

        k = 0
        while x >= 2:
            x /= 2
            k += 1
        assert x >= 1
        low, h = series(x)
        a, b = series(F(2))
        return low + k * a, h + k * b

    # delta = -20716 + 408.074 T + .027977 T^2 -60.861 T ln T -14000/T
    A = 14518 + 2388 - 2 * 18811
    B = F("128.435") + F("251.453") + 2 * F("14.093")
    C = F(".008709") + F(".019268")
    D = F("-21.494") - F("39.367")
    E = -265000 + 251000
    assert (A, B, C, D, E) == (-20716, F("408.074"), F(".027977"), F("-60.861"), -14000)
    L, H = F("689.15"), F("730.15")
    # Derivative interval.
    dl = B + 2 * C * L + D * (1 + log_bounds(H)[1]) - E / H**2
    dh = B + 2 * C * H + D * (1 + log_bounds(L)[0]) - E / L**2
    assert dl < dh < 0

    def delta(t, k):
        return A + B * t + C * t * t + D * t * log_bounds(t)[k] + E / t

    d0, d1 = delta(H, 1), delta(L, 0)
    assert -1000 < d0 < d1 < -200
    rt = F("8.314462618")
    yl = (F(18895) - d1) / (rt * H)
    yh = (F(18895) - d0) / (rt * L)

    def exp_bounds(x, n=55):
        v = s = F(1)
        for i in range(1, n + 1):
            v *= x / i
            s += v
        return s, s + v * x / (n + 1) / (1 - x / (n + 2))

    u0, u1 = 1 / exp_bounds(yh)[1], 1 / exp_bounds(yl)[0]
    assert F(".03") < u0 < u1 < F(".05")
    # Exact lower bounds for all three coefficients over each interval.
    for i in FEEDS:
        li, n, r = [F(int(round(x * 1000)), 1000) for x in DATA[i].x]
        assert li + n + r == 1
        min_R = r - li + n * u0 / (1 - u0)
        min_LR = 2 * (li - n * u1 / (1 - u1))
        min_LN = n / (1 - u0)
        assert min(min_R, min_LR, min_LN) > 0
        yield dict(
            id=i,
            from_K=float(L),
            to_K=float(H),
            d_lo=float(d0),
            d_hi=float(d1),
            deriv_lo=float(dl),
            deriv_hi=float(dh),
            u_lo=float(u0),
            u_hi=float(u1),
            min_R=float(min_R),
            min_LR=float(min_LR),
            min_LN=float(min_LN),
            safe_transfer_pp=100 * float(min(min_R / 2, min_LR * (1 - u1) / 2, n)),
        )


def perturb():
    # Sensitivities only. Vary the solid substitution penalty, or raise the
    # compound formation energy in J per mole of salt. No parameter estimation.
    for t in (689.15, 699.15, 709.65, 720.15, 730.15):
        _, _, d0, _ = plane(t)
        for dp in (-5000, 0, 5000, 10000):
            for dc in (-500, -250, 0, 100, 200, 250, 500):
                s, y, d, u = plane(t, dc, PEN + dp)
                w = [amounts(DATA[i].x, u) for i in FEEDS]
                yield dict(
                    T_K=t,
                    penalty_shift=dp,
                    compound_shift=dc,
                    shift_limit=-d0 / 2,
                    u=u,
                    limiting_fraction=min(map(min, w)),
                    interior=int(d < 0 and u < 0.085 and min(map(min, w)) > 0),
                )


if __name__ == "__main__":
    save(OUT / "facet.csv", verify())
    save(OUT / "paired_events.csv", pairs())
    save(OUT / "rational_enclosure.csv", intervals())
    save(OUT / "solid_sensitivity.csv", perturb())
    print("LR stability boundary in K", brentq(lambda t: plane(t)[2], 500, 750))
