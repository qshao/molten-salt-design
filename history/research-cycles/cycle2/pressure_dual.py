"""Dual certificates for an activity bound from upper limits on metal signals.

The selected two signals are Li and Na. K is unused. All inferred bounds allow
other unobserved species with nonnegative metal atom counts. See VAPOR.md.
"""

from functools import lru_cache
from itertools import product
import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares, brentq
from mixed_vapor import exchange, ELEMENTS, MS
from vapor_ratio import reference, BASE, compute, host, g
from context41 import R, OUT, save, read, drives
from mpmath import iv

X = host(0.0)[:3]
MASS = X @ MS
TE = 732.9
HEAT = {"assessment": 18051.0, "plus10": 18051 * 1.1, "Powers": 399 * MASS}
CPL = {
    "assessment": None,
    "ANL2021": 1.644,
    "DSC_low": 1.61,
    "DSC": 1.79,
    "DSC_high": 1.97,
    "MDSC_low": 2.12,
    "MDSC": 2.25,
    "MDSC_high": 2.38,
}
SH = np.array(
    [
        [41.75837, 18.71110, 0.693674, -0.992621, -0.487055],
        [53.00220, -5.95215, 12.56350, 0.378227, -0.489113],
        [46.53612, 13.96661, -2.385212, 2.844677, -0.140770],
        [-254.3834, 474.8003, -246.4832, 43.88472, 43.509],
    ]
)


def cp_s(t):
    return X @ (
        SH[[0, 1, 2 if t <= 900 else 3]]
        @ np.array([(t / 1000) ** n for n in (0, 1, 2, 3, -2)])
    )


def ss_correction():
    u = np.exp(-18895 / R / TE)
    v = (1 - u) * np.exp(-24770 / R / TE)
    kf = X[2] / (1 - v)
    na = (X[1] - kf * v) / (1 - u)
    return X @ np.log([1, 1 - u, 1 - v]), na * u * 18895 + kf * v * 24770


@lru_cache(None)
def pure(t, ref):
    if ref == "SP":
        v = drives("LNK", "F", np.zeros(3), t)
        return np.array([v[k] for k in "LNK"])
    recs = read(BASE / "janaf.csv")

    def solid(no):
        (row,) = [
            q for q in recs if q["table"] == f"F-{no:03d}" and float(q["T_K"]) == t
        ]
        return (
            float(row["Hf298_J_mol"])
            + float(row["H_inc_J_mol"])
            - t * float(row["S_J_mol_K"])
        )

    return np.array([g(n, t) - solid(n) for n in [23, 35, 19]])


@lru_cache(None)
def total(t, cp="assessment", h="assessment", ss=True, ref="JANAF"):
    le, c = ss_correction() if ss else (0.0, 0.0)

    def cp_l(u):
        return (
            69.822 + 0.000679 * u + 2137152 / u**2
            if CPL[cp] is None
            else CPL[cp] * MASS
        )

    value, err = quad(
        lambda u: (cp_l(u) - cp_s(u)) * (1 / u - 1 / t),
        TE,
        t,
        points=[900.0] if t > 900 else [],
        epsabs=1e-11,
    )
    assert err < 1e-7
    return (
        R * t * le - t * ((HEAT[h] + c) * (1 / TE - 1 / t) + value) - X @ pure(t, ref)
    )


def matrix(t, level, mult=1):
    # L, N, L2, N2, LN, LK, NK. Unobserved K and K2 have zero weight.
    w = np.array(
        [[1, 0, 0], [0, 1, 0], [2, 0, 0], [0, 2, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]]
    )
    m, d = np.array([reference(el, t) for el in ELEMENTS[:3]]).T
    q = exchange(t, level).copy()
    q[1] *= mult
    coeff = np.r_[m[:2], d[:2], q * np.sqrt(d[[0, 0, 1]] * d[[1, 2, 2]])]
    return w, coeff


def solve(t, bounds, level, mult=1):
    """Generate a feasible dual by solving smooth stationarity equations."""
    w, p = matrix(t, level, mult)

    def parts(y):
        a = y[:3]
        wt = np.exp(y[3:])
        ps = p * np.exp(w @ a)
        return ps, wt, ps * (w[:, :2] @ wt)

    def f(y):
        ps, wt, alpha = parts(y)
        return np.r_[(w.T @ alpha - X) / X, (w[:, :2].T @ ps - bounds) / bounds]

    z = least_squares(
        f, np.log([0.18, 0.11, 0.21, 0.15, 0.25]), gtol=1e-13, xtol=1e-13, ftol=1e-13
    )
    assert np.max(abs(f(z.x))) < 1e-8
    ps, wt, alpha = parts(z.x)
    assert min(alpha) > 0
    r = R * t * (z.x[:3] @ X)
    return r, wt, alpha, np.exp(z.x[:3])


def certify(t, bounds, level, wt, alpha):
    """Round to a simple rational feasible decomposition, then use intervals.

    Positive binary64 inputs p and upper limits are taken as fixed.
    """
    iv.dps = 42
    w, p = matrix(t, level)
    # x=(465,115,420)/1000. Restore the monomers and LK from mass balance.
    n = 10**10
    a = [int(round(k * n)) for k in alpha]
    a[5] = 420 * (n // 1000) - a[6]
    a[0] = 465 * (n // 1000) - 2 * a[2] - a[4] - a[5]
    a[1] = 115 * (n // 1000) - 2 * a[3] - a[4] - a[6]
    assert min(a) > 0 and np.array_equal(
        w.T @ a, np.array([465, 115, 420]) * (n // 1000)
    )
    I = iv.mpf
    weights = [int(round(v * n)) for v in wt]
    assert min(weights) > 0
    budget = sum(I(float(u)) * b for u, b in zip(bounds, weights))
    v = 0
    for i, ai in enumerate(a):
        cost = I(float(p[i])) * int(w[i, :2] @ weights)
        v += I(ai) / n * iv.log(I(ai) * budget / (sum(a) * cost))
    upper = v * I(float(R)) * int(t)
    return float(upper.b) + 1e-6, "/".join(map(str, a)), "/".join(map(str, weights))


def run():
    r = compute()[-1]
    raw = np.array([r["Li"], r["Na"]])
    target = []
    t = 1100.0
    for ref, cp, h, ss in product(["JANAF", "SP"], CPL, HEAT, [True, False]):
        target.append(
            dict(T=t, ref=ref, cp=cp, h=h, ss=int(ss), g=total(t, cp, h, ss, ref))
        )
    save(OUT / "host_caloric.csv", target)
    assert abs(total(t, ref="SP") + 11613) < 1.0
    print("caloric", total(t), min(q["g"] for q in target), max(q["g"] for q in target))
    dual = []
    inverses = []
    for source, obs in [("raw", raw), ("rounded", np.array([3.1, 0.4]))]:
        for level, factor in product(
            ["MP2", "HF", "classical", "statistical"], [1.0, 1.15]
        ):
            b = obs * factor
            gstar, wt, alpha, acts = solve(t, b, level)
            upper, mass, weights = certify(t, b, level, wt, alpha)
            assert -1e-6 < upper - gstar < 1e-4
            dual.append(
                dict(
                    source=source,
                    level=level,
                    factor=factor,
                    Li_bound=b[0],
                    Na_bound=b[1],
                    denominator=10**10,
                    mass=mass,
                    weights=weights,
                    upper=upper,
                    **dict(zip(ELEMENTS, acts)),
                    gap_main=total(t) - upper,
                    gap_full=min(q["g"] for q in target) - upper,
                )
            )
            if source == "raw":
                print(level, factor, round(upper), round(dual[-1]["gap_full"]))
        for name, goal in [
            ("central", total(t)),
            ("lowest", min(z["g"] for z in target)),
        ]:

            def f(u):
                return solve(t, obs * u, "MP2")[0] - goal

            factor = brentq(f, 0.5, 5.0)
            for u in (1.0, 1.15):

                def diff(mult):
                    return solve(t, obs * u, "MP2", mult)[0] - goal

                m = brentq(diff, 0.05, 2.0)
                inverses.append(
                    dict(
                        source=source,
                        anchor=name,
                        g_eq=goal,
                        min_common_factor=factor,
                        signal_factor=u,
                        exchange_multiplier=m,
                        limiting_LiK=exchange(t)[1] * m,
                        destabilization=-R * t * np.log(m),
                    )
                )
    save(OUT / "host_dual.csv", dual)
    save(OUT / "host_threshold.csv", inverses)


if __name__ == "__main__":
    run()
