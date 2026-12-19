"""Curvature and melting enthalpy required by two nearby reported upper transitions.

All Δh values per mole of formula units. Bounds concern a single homogeneous
liquid and an unchanged named solid with the specified composition.
"""

from context42 import OUT, save, DATA, variants, states, drives, R, tangent
import numpy as np
from scipy.special import rel_entr


def xli(n, u):
    return np.array([(1 - n) * u, n, (1 - n) * (1 - u)])


# Cover the entire permitted solid with five endpoints. All upper bounds below
# are convex in the trial composition. The exchange enthalpy of LN is affine.
SOLID = {
    "L": np.array([1.0, 0, 0]),
    "N": np.array([0.0, 1, 0]),
    "C": np.array([0.0, 0, 1]),
    "LC": np.array([0.5, 0, 0.5]),
    "LN": np.array([0.085, 0.915, 0]),
}
B = xli(0.40, 0.35)
A = np.array(DATA[713].x)
TA = DATA[713].t + 10
TB = 1037.3 - 10


def terms(a, b, y):
    # Logarithmic mean at equal concentrations supplied by series.
    d = b - a
    u = d / a
    logs = np.log1p(u)
    m = np.divide(logs, d, out=1 / a, where=d != 0)
    p = y @ logs
    # integral of squared speed and of squared norm of solid ray
    norm = rel_entr(b, a).sum() + rel_entr(a, b).sum()
    v = (y * y) @ m - 1
    q = np.sqrt(max(0.0, norm * v))
    assert q > abs(p) - 1.0e-9
    return p, q


def hbudget(a, b, y, lo, hi, low, high):
    p, q = terms(a, b, y)
    return R / 2 * ((high + low) * p + (high - low) * q) / (1 / lo - 1 / hi)


def needed(a, b, y, lo, hi, low, h):
    p, q = terms(a, b, y)
    return (
        (2 * h * (1 / lo - 1 / hi) / R + low * (q - p)) / (p + q)
        if p + q > 1.0e-13
        else np.inf
    )


def point(m, x, t, k):
    mu = m("LNC", "F", x, t)
    if k != "LN":
        return states("LNC", "F", mu, t)[k][0]
    d = drives("LNC", "F", mu, t)
    y = SOLID["LN"][0]
    return (
        (1 - y) * d["N"]
        + y * (d["L"] - 18895)
        - R * t * (y * np.log(y) + (1 - y) * np.log(1 - y))
    )


def enthalpy(m, x, k, L, U):
    return (point(m, x, L, k) * U - point(m, x, U, k) * L) / (U - L)


def limits():
    rows = []
    for n in [713, 711, 13, 693]:
        a = np.array(DATA[n].x)
        L = DATA[n].t + 10
        for k, y in SOLID.items():
            p, q = terms(a, B, y)
            for T in [1037.3, 1040.6]:
                U = T - 10
                for low in [0.0, 0.2, 0.5]:
                    rows.append(
                        dict(
                            id=n,
                            liquid_K=L,
                            high_reading_K=T,
                            cold_K=U,
                            solid=k,
                            low=low,
                            p=p,
                            q=q,
                            **{
                                f"H_at_{j}": hbudget(a, B, y, L, U, low, j)
                                for j in [1, 2, 3, 4, 6, 8, 10]
                            },
                            **{
                                f"max_required_{j}k": needed(
                                    a, B, y, L, U, low, j * 1.0e3
                                )
                                for j in [0, 5, 10, 15, 20, 25, 30]
                            },
                        )
                    )
    save(OUT / "budget.csv", rows)
    for q in rows:
        if q["low"] == 0 and q["high_reading_K"] == 1037.3 and q["id"] == 713:
            print(q["solid"], round(q["H_at_2"]), round(q["max_required_10k"], 2))


def compare():
    checks = []
    for name, m in variants().items():
        for U in [TB, 1030.6]:
            for t in (TA, U):
                values = []
                for step in np.linspace(0.0, 1.0, 9):
                    x = A + step * (B - A)
                    d = tangent(x)
                    H = m.state("LNC", "F", x, t).h
                    values.append(1 + np.linalg.eigvalsh(d.T @ H @ d) / (R * t))
                for k, y in SOLID.items():
                    a = B if t == TA else A
                    h = enthalpy(m, a, k, TA, U)
                    diff = point(m, B, t, k) - point(m, A, t, k)
                    required = t * (1 / TA - 1 / U) * h
                    assert (
                        abs(
                            diff
                            - required
                            - t * (point(m, B, U, k) / U - point(m, A, TA, k) / TA)
                        )
                        < 1.0e-6
                    )
                    bound = hbudget(A, B, y, TA, U, 0.0, 2.0)
                    checks.append(
                        dict(
                            model=name,
                            T_path=t,
                            T_cold=U,
                            phase=k,
                            h_at=("B" if t == TA else "A"),
                            H=h,
                            max_allow_at_2=bound,
                            sample_curvature_lower=np.min(values),
                            sample_curvature_upper=np.max(values),
                            required_M=needed(A, B, y, TA, U, 0.0, h),
                            change_Jmol=diff,
                            needed_Jmol=required,
                            missing_Jmol=required - diff,
                        )
                    )
    save(OUT / "pair_h.csv", checks)
    print(
        "smallest thermal",
        min(r["H"] for r in checks),
        "largest curvature",
        max(r["sample_curvature_upper"] for r in checks),
    )
    print("smallest need", min(r["required_M"] for r in checks))


def secant_floor(a, b, y, m, M, h, t_a, t_b):
    p, q = terms(a, b, y)
    rate = R / 2 * ((m + M) * p + (M - m) * q) / h
    # Require 1/(t_a+d) - 1/(t_b-d) <= rate. If rate <0,
    # the half-gap limit uses only order and a positive caloric response.
    if rate <= 0:
        return (t_b - t_a) / 2
    w = t_a + t_b
    return max(0.0, w / (1 + w * rate / 2 + np.hypot(1, w * rate / 2)) - t_a)


def floor():
    rows = []
    for low, high in [
        (0.0, 2),
        (0.2, 2),
        (0.0, 3),
        (0.2, 4),
        (0.0, 4),
        (0.0, 6),
        (0.0, 10),
    ]:
        for h in (5000.0, 10000.0, 15000.0, 18000.0, 20000.0, 25000.0):
            for b in (1037.3, 1040.6):
                v = {
                    k: secant_floor(A, B, y, low, high, h, TA - 10, b)
                    for k, y in SOLID.items()
                }
                rows.append(
                    dict(low=low, high=high, min_H=h, obs=b, **v, all_K=min(v.values()))
                )
    save(OUT / "pair_floor.csv", rows)


if __name__ == "__main__":
    limits()
    compare()
    floor()
