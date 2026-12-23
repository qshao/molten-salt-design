"""Least variation in partial log activity compatible with liquidus intervals."""

from analysis import OUT, LIQUIDS, R, l
import numpy as np
import pandas as pd
from scipy.optimize import linprog


def window(k, i, x, t, strain=True):
    p = LIQUIDS[k]
    if strain:
        h, s = l.reference(p, l.Jet(x, 1))
    else:
        h,s = (l.poly(p[prop],l.Jet(x,1)) for prop in ("H","S"))
    y = x if i == 0 else 1 - x
    return (
        -(l.fusion(p["salts"][i], t) + h.v + (1 - i - x) * h.d) / (R * t)
        + (s.v + (1 - i - x) * s.d) / R
        - np.log(y)
    )


def minimum(k, i, d, tol, strain=True):
    c = LIQUIDS[k]["x_e"]
    w = c if i == 0 else 1 - c
    at_contact = abs(d.x - c) < 1e-12
    if (abs(d.loc[at_contact, "observed"] - LIQUIDS[k]["T_e"]) > tol).any():
        return None, []
    d = d[~at_contact & ((d.x < c) if i else (d.x > c))]
    # A pure observation must contain the fixed melting point. Count y=1 once.
    melt = l.liquidus(k, 1 - i)
    pure = d.x == 1 - i
    if (abs(d.loc[pure, "observed"] - melt) > tol).any():
        return None, []
    d = d[~pure]
    vals = [("e", w, 0.0, 0.0)]
    for t in d.sort_values("x", ascending=not i).itertuples():
        lo = max(LIQUIDS[k]["T_e"], t.observed - tol)
        hi = min(melt, t.observed + tol)
        if hi < lo:
            return None, []
        a, b = window(k, i, t.x, lo, strain), window(k, i, t.x, hi, strain)
        assert a <= b
        y = 1 - t.x if i else t.x
        if y == vals[-1][1]:
            ident, _, lo_prior, hi_prior = vals.pop()
            a, b = max(a, lo_prior), min(b, hi_prior)
            if a > b:
                return None, []
            vals.append((ident + "+" + t.id, y, a, b))
        else:
            vals.append((t.id, y, a, b))
    vals.append(("pure", 1, 0.0, 0.0))
    n = len(vals)
    seq = []
    pos = 0.0
    tv = 0.0
    for label, y, a, b in vals:
        z = min(max(pos, a), b)
        tv += abs(z - pos)
        seq.append(
            dict(
                system=k,
                salt=LIQUIDS[k]["salts"][i],
                tol=tol,
                id=label,
                y=y,
                lo=a,
                hi=b,
                path=z,
                step=z - pos,
            )
        )
        pos = z
    # Independent linear program. Interval constraints alone relax full liquid stability.
    J = np.diff(np.eye(n), axis=0)
    A = np.vstack([np.c_[J, -np.eye(n - 1)], np.c_[-J, -np.eye(n - 1)]])
    lp = linprog(
        np.r_[np.zeros(n), np.ones(n - 1)],
        A,
        np.zeros(2 * n - 2),
        bounds=[(v[2], v[3]) for v in vals] + [(0, None)] * (n - 1),
        method="highs",
    )
    assert lp.success and abs(lp.fun - tv) < 1e-8
    return tv / 2, seq


def run():
    a = pd.read_csv(OUT / "states.csv", dtype={"id": str})
    b = pd.read_csv(OUT / "areas.csv")
    rows = []
    steps = []
    for k, i, limits in [
        ("NR-F", 0, [9.78, 10, 12, 15, 20, 23.48]),
        ("NR-F", 1, [9.78, 10, 12, 15, 20, 23.48]),
        ("NC-F", 0, [20, 23.48, 24, 25, 28]),
        ("NC-F", 1, [20, 23.48, 24, 25, 28]),
        ("LK-Cl", 0, [23.09, 24, 25]),
        ("LK-Cl", 1, [23.09, 24, 25]),
    ]:
        q = a[(a.system == k) & (a.source != "SP_ref49")]
        for tol in limits:
            z, seq = minimum(k, i, q, tol)
            alt, _ = minimum(k, i, q, tol, False)
            if z is None:
                continue
            steps += seq
            salt = LIQUIDS[k]["salts"][i]
            opt = b.query("system==@k and salt==@salt").iloc[0].area
            rows.append(
                dict(
                    system=k,
                    salt=salt,
                    tol=tol,
                    lower=z,
                    without_strain=alt,
                    model=opt,
                    fraction=z / opt,
                    active=" ".join(v["id"] for v in seq if abs(v["step"]) > 1e-8),
                )
            )
    tab = pd.DataFrame(rows)
    print(tab.round(5).to_string(index=False))
    tab.to_csv(OUT / "lower.csv", index=False)
    c = pd.DataFrame(steps)
    c.to_csv(OUT / "witness.csv", index=False)
    print(
        c.query("salt=='NaF' and (tol==10 or tol==23.48) and abs(step)>1e-8").to_string(
            index=False
        )
    )
    for k in ["NC-F", "NR-F"]:
        s = a.query("system==@k")
        for _, q in s.iterrows():
            x = q.x
            j = int(x < LIQUIDS[k]["x_e"])
            assert abs(window(k, j, x, q["T"]) - q.partial) < 1e-9
            assert abs(window(k, j, x, q.strain)) < 1e-9


if __name__ == "__main__":
    run()
