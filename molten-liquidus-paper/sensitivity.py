"""Reconstruct the two NaF branches independently, then verify minimum variation by LP."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.integrate import quad
from numpy.polynomial import Polynomial as Poly

root = Path(__file__).resolve().parent
paper = root
inputs = json.loads((paper / "calculator/constants.json").read_text())
R = inputs["R"]
obs = pd.read_csv(paper / "calculator/observations.csv", dtype={"id": str})
X = Poly([0.0, 1.0])
Z = X * (1 - X)


profiles = []
limits = []


def test(key, tol, shift=0.0, common=False, omit=False, enthalpy=False):
    p = inputs["liquids"][key]
    c = p["x_e"]
    Te = p["T_e"]

    def scale(T):
        return Te / T if enthalpy else 1.0

    H = Poly(p["H"]) + p["strain"] * Z * (X - c) ** 2
    S = Poly(p["S"])
    rows = obs[obs.system == key].set_index("id").copy()
    rows.loc[rows.source == "Lipkina", "observed"] += shift

    if common:
        rows.loc[["57", "69"], "x"] = 0.400
    if omit:
        rows = rows[rows.source != "SP_ref49"]

    def L(x, i, T):
        a, b, d, e, g = inputs["fusion"][p["salts"][i]]
        F = a + b * T + d * T * T + e * T * np.log(T) + g / T
        h = H(x) + (1 - i - x) * H.deriv()(x)
        s = S(x) + (1 - i - x) * S.deriv()(x)
        return -np.log([x, 1 - x][i]) - (F + h) / (R * T) + s / R

    def limit(ident, lo=True):
        row = rows.loc[ident]
        t = row.observed + (-tol if lo else tol)
        return L(row.x, 0, t) / scale(t)

    if key == "NR-F":
        ids = ["O6"]
        vals = [limit("O6")]
    else:
        ids = ["57", "68", "55", "66", "64"]
        q1 = max(0.0, limit("57"))
        q2 = limit("68", False)
        q3 = limit("55")
        q5 = max(limit("64"), 0.0)
        q4 = min(limit("66", False), max(q3, q5))
        vals = [q1, q2, q3, q4, q5]
        if shift:
            del ids[3], vals[3]
    xs = np.r_[c, rows.loc[ids].x, 1.0]
    qs = np.r_[0, vals, 0]
    if enthalpy and tol == 23.48:
        np.testing.assert_allclose(
            vals, [0.016272, -0.020861, 0.021363, 0.017125, 0.010661], atol=5e-7, rtol=0
        )
    inc = np.diff(qs)
    assert np.all(np.diff(xs) > 0)
    turns = np.count_nonzero(np.diff(np.sign(inc[inc != 0])))
    slopes = inc / np.diff(np.log(xs))

    def q(x):
        if x <= c or x >= 1:
            return 0.0
        j = np.searchsorted(xs, x) - 1
        u = np.log(x / xs[j]) / np.log(xs[j + 1] / xs[j])
        return qs[j] * (1 - u) ** 2 * (1 + 2 * u) + qs[j + 1] * u * u * (3 - 2 * u)

    def f(x):
        if x <= c:
            return 0.0
        return (1 - x) * quad(
            lambda t: q(t) / (1 - t) ** 2,
            c,
            x,
            points=xs[(xs > c) & (xs < x)],
            epsabs=1e-12,
        )[0]

    if tol == 24 and not shift and not enthalpy and (common or key == "NR-F"):
        for ident, y, value in zip(ids, xs[1:-1], vals):
            limits.append(dict(system=key, id=ident, x=y, q=value, entropy=-R * value))
        for y in np.unique(np.r_[xs, np.linspace(c, 1, 1501)]):
            j = max(0, np.searchsorted(xs, y) - 1)
            u = np.log(y / xs[j]) / np.log(xs[j + 1] / xs[j])
            profiles.append(
                dict(system=key, x=y, q=q(y), delta_Gamma=6 * u * (1 - u) * slopes[j])
            )
    # Gamma is affine in inverse temperature. The correction on each
    # piece is 6u(1-u) times the secant slope in log mole fraction.
    gb = 1.0
    for T in [600, 1300]:
        ref = 1 + Z * (H.deriv(2) / T - S.deriv(2)) / R
        roots = ref.deriv().roots()
        for a, b, s in zip(np.r_[0, xs[:-1]], xs, np.r_[0, slopes]):
            critical = [a, b] + [
                r.real for r in roots if abs(r.imag) < 1e-9 and a < r.real < b
            ]
            gb = min(gb, min(ref(np.asarray(critical))) + 1.5 * min(0, s) * scale(T))
    errors = []
    for r in rows.itertuples():
        x = r.x
        i = int(x < c)
        mu = [q(x), (f(x) - x * q(x)) / (1 - x)]
        T = brentq(lambda t: L(x, i, t) - mu[i] * scale(t), 600, 1300)
        assert mu[1 - i] * scale(T) - L(x, 1 - i, T) < 0
        errors.append(abs(T - r.observed))
    assert max(errors) <= tol + 1e-8 and gb > 0
    area = sum(abs(inc)) / 2
    assert abs(area - (vals[0] if key == "NR-F" else q1 - q2 + max(q3, q5))) < 1e-10
    # Gibbs-Duhem gives dQ_B = -x/(1-x) dQ_A. Both components' extrema are at knots.
    # Integrate in log composition to handle the limit x -> 1.
    qb = [0.0]
    for x1, x2, dy in zip(xs, xs[1:], inc):
        length = np.log(x2 / x1)
        change = (
            -6
            * dy
            * quad(
                lambda u: u * (1 - u) / np.expm1(-np.log(x2) + (1 - u) * length),
                0.0,
                1.0,
            )[0]
        )
        qb.append(qb[-1] + change)
    for x, expected in zip(xs[:-1], qb[:-1]):
        assert abs((f(x) - x * q(x)) / (1 - x) - expected) < 1e-10
    dh = [max(abs(np.array(Q))) * R * Te if enthalpy else 0.0 for Q in [qs, qb]]
    heat = []
    for i, salt in enumerate(p["salts"]):
        a, b, d, e, g = inputs["fusion"][salt]
        # Fusion enthalpy is concave in T in this interval for the salts used.
        assert max(-2 * d + 4 * g / T**3 for T in [600, 1300]) < 0
        h = H + (1 - i - X) * H.deriv()
        extrema = [0, 1] + [
            r.real for r in h.deriv().roots() if abs(r.imag) < 1e-9 and 0 < r.real < 1
        ]
        heat.append(
            min(a - d * t * t - e * t + 2 * g / t for t in [600, 1300])
            + min(h(np.array(extrema)))
            - dh[i]
        )
    assert min(heat) > 0
    return dict(
        n=len(rows),
        correction="enthalpy" if enthalpy else "entropy",
        max_abs_dh_A=dh[0],
        max_abs_dh_B=dh[1],
        heat_lower_bound=min(heat),
        system=key,
        common=common,
        omit_replot=omit,
        tolerance=tol,
        shift=shift,
        M_at_Te=area,
        TV_entropy=0.0 if enthalpy else 2 * R * area,
        reversals=turns,
        lower_Gamma=gb,
        maximum=max(errors),
        rms=np.mean(np.square(errors)) ** 0.5,
    )


def calculate():
    from bounds import minimum

    results = []
    for key in ["NR-F", "NC-F"]:
        cs = key == "NC-F"
        data = obs[(obs.system == key) & (obs.source != "SP_ref49")].copy()
        unstrained = minimum(key, 0, data, 23.48, False)[0]
        assert abs(unstrained - (0.06692 if cs else 0.04705)) < 5e-6
        print("Strain-free", key, unstrained)
        if not cs:
            rem = data[data.id != "O6"]
            for t in [23.48, 24]:
                assert minimum(key, 0, rem, t)[0] == 0
        for common in [False, True] if cs else [False]:
            rows = data.copy()
            if common:
                rows.loc[rows.id.isin(["57", "69"]), "x"] = 0.4
                assert minimum(key, 0, rows, 23.48)[0] is None
            for t in [23.48, 24, 25, 26, 27]:
                if common and t < 24:
                    continue
                for shift in (
                    [0.0, -4.0] if cs and t == (24 if common else 23.48) else [0.0]
                ):
                    cur = rows.copy()
                    cur.loc[cur.source == "Lipkina", "observed"] += shift
                    r = test(key, t, shift, common, omit=cs)
                    m, v = minimum(key, 0, cur, t)
                    assert abs(r["M_at_Te"] - m) < 1.0e-10
                    steps = [np.sign(a["step"]) for a in v if abs(a["step"]) > 1.0e-10]
                    assert np.count_nonzero(np.diff(steps)) == r["reversals"]
                    results.append(r)
    for omit in (True, False):
        results.append(test("NC-F", 23.48, omit=omit, enthalpy=True))
    results.append(test("NC-F", 24, common=True, omit=True, enthalpy=True))
    pd.DataFrame(profiles).to_csv(root / "results/profiles24.csv", index=False)
    pd.DataFrame(limits).to_csv(root / "results/limits24.csv", index=False)
    df = pd.DataFrame(results)
    print(df.round(6).to_string(index=False))
    df.to_csv(root / "results/sensitivity.csv", index=False)


calculate()

# NaF-rich one-sided slope at the eutectic. No contribution to curvature
# from the interpolation at c, where its first derivative is zero.
p = inputs["liquids"]["NR-F"]
c, Te = p["x_e"], p["T_e"]
H = Poly(p["H"]) + p["strain"] * Z * (X - c) ** 2
S = Poly(p["S"])
a, b, d, e, g = inputs["fusion"]["NaF"]
h = a - d * Te**2 - e * Te + 2 * g / Te + H(c) + (1 - c) * H.deriv()(c)
gamma = 1 + Z(c) * (H.deriv(2)(c) / Te - S.deriv(2)(c)) / R
factors = np.array([gamma, gamma + (p["factor_ceiling"] - gamma) / 3])
print("One-sided slopes (K per mole fraction)", R * Te**2 * factors / (c * h))
print("Temperature slope ratio", factors[1] / factors[0])

np.testing.assert_allclose(R * Te**2 * factors / (c * h), [700, 2312], atol=0.5, rtol=0)
