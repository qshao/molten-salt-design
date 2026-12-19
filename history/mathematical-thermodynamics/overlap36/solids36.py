"""Compare at fixed composition against pure phases, mixed solids and compounds.

Energies in J per mole of salt, mixing potentials relative to pure liquids.
"""

import math
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy, expit
from ladder35 import R, read, save, salts, PHASES, composition, fusion, state

STANDARD = {
    q["salt"]: np.array([float(q[k]) for k in ("tm", "a", "b", "c", "e", "f")])
    for q in read("fusion", "inputs")
}
SP = {(q["s"], q["a"]): q for q in read("sangster", "inputs")}
HENRY = {
    "LN": ("L", 18895.0, 0.085),
    "NK": ("N", 24770.0, 0.05),
    "KC": ("K", 10448.0, 0.25),
}
FIXED = ("cluster", ("field", "screen", "relax"))
IDEAL = ("ideal", "none")


def entropy(x):
    return xlogy(x, x) + xlogy(1 - x, 1 - x)


@lru_cache(None)
def standard(s, a):
    return np.stack([STANDARD[k] for k in salts(s, a)], axis=1)


def raw(s, a, t):
    tm, h, b, c, e, f = standard(s, a)
    return h + t * (b + c * t + e * math.log(t)) + f / t


def trans(t):
    return -1806 + t * (87.773 + 0.008580 * t - 13.874 * math.log(t))


def costs(s, a, t, kind="table"):
    """Return (pure liquid minus high solid, beta to best CsCl correction)."""
    has_cs = a == "Cl" and "C" in s
    if kind == "table":
        return raw(s, a, t), max(0.0, trans(t)) if has_cs else 0.0
    v = fusion(s, a, t, cp=kind == "delta")
    shift = 3765.0 * max(0, 1 - t / 743.0) if has_cs else 0.0
    if has_cs:
        v[s.index("C")] -= shift
    return v, shift


def sp_terms(s, a, x, t):
    """Binary assessment. Returns mixing potentials, integral excess G and H."""
    q = SP[s, a]
    k = s.index(q["x"])
    u = x[k]
    y = u * (1 - u)
    h0, h1, h2, h12, s0, s1 = (
        float(q[k]) for k in ("h0", "h1", "h2", "h12", "s0", "s1")
    )
    h = h0 + h1 * u + h2 * u * u + h12 * y
    g = h - t * (s0 + s1 * u)
    dg = (1 - 2 * u) * g + y * (h1 + 2 * h2 * u + h12 * (1 - 2 * u) - t * s1)
    mu = R * t * np.log(x) + y * g - u * dg
    mu[k] += dg
    return mu, y * g, y * h


def solutions(pair, t):
    # The independent composition y is Na, Na, K respectively.
    if pair == "LN":
        return "N", 9800.0, -5200.0
    if pair == "NK":
        return "N", 14333.0 + t * (32.796 - 5.593 * math.log(t)), 3278.0
    if pair == "KC":
        return "K", 5957.0, 6044.0
    raise ValueError(pair)


def solid_max(d0, d1, t, A, B, limit=1.0):
    """max over y of (1-y)d0+y d1 - Gmix_s. Enumerate all local maxima."""
    rt = R * t
    if A == 0 and B == 0:
        y = min(limit, expit((d1 - d0) / rt))
        return d0 + y * (d1 - d0) - rt * entropy(y), y

    def second(y):
        return rt / (y * (1 - y)) + 2 * (B - A) - 6 * B * y

    def first(y):
        return (
            rt * math.log(y / (1 - y)) + A * (1 - 2 * y) + B * y * (2 - 3 * y) + d0 - d1
        )

    def value(y):
        return d0 + y * (d1 - d0) - rt * entropy(y) - y * (1 - y) * (A + B * y)

    eps = 1.0e-14
    cuts = [eps, min(limit, 1 - eps)]
    if 4 * rt + min(2 * (B - A), -2 * A - 4 * B) < 0:
        # second is strictly convex and has at most two roots.
        floor = brentq(
            lambda y: rt * (2 * y - 1) / (y * (1 - y)) ** 2 - 6 * B, eps, 1 - eps
        )
        if second(floor) < 0:
            for lft, rgt in [(eps, floor), (floor, 1 - eps)]:
                r = brentq(second, lft, rgt)
                if r < cuts[-1]:
                    cuts.insert(-1, r)
    candidates = [0.0, limit]
    for lo, hi in zip(cuts, cuts[1:]):
        if first(lo) <= 0 <= first(hi):
            candidates.append(brentq(first, lo, hi, xtol=5.0e-15))
    return max((value(y), y) for y in candidates)


def compound(a, t, mode):
    # Table A4 formation from pure liquids and sensitivities to the chloride ambiguity.
    if a == "F":
        return 0.5, -22300 + 18.011 * t
    x = 2 / 3 if mode in ("printed", "rebuild_print") else 1 / 3
    if mode in ("rebuild", "rebuild_print"):
        g = sp_terms("LC", "Cl", np.array([x, 1 - x]), t)[1]
        return x, g + R * t * entropy(x) - (16340 - 24.519 * t)
    return x, -22172 + 24.336 * t


def phase(s, a, t, mu, kind="table", mode="mixed"):
    """Return (largest liquid minus solid driving energy, solid name, solute fraction)."""
    df, shift = costs(s, a, t, kind)
    dc = mu + df
    v = {c: (dc[i] + (shift if c == "C" else 0), c, 1.0) for i, c in enumerate(s)}
    if mode == "pure":
        return max(v.values())
    for pair in ("LN", "NK", "KC"):
        if not all(c in s for c in pair):
            continue
        if a == "Cl":
            solute, A, B = solutions(pair, t)
            solvent = pair.replace(solute, "")
            q, y = solid_max(dc[s.index(solvent)], dc[s.index(solute)], t, A, B)
        else:
            solute, c, cap = HENRY[pair]
            if mode == "unlimited":
                cap = 1.0
            solvent = pair.replace(solute, "")
            q, y = solid_max(
                dc[s.index(solvent)], dc[s.index(solute)] - c, t, 0.0, 0.0, cap
            )
        v[pair] = (q, solvent + "+" + solute, y)
    if "L" in s and "C" in s and mode != "solutions":
        x, g = compound(a, t, mode)
        v["LC"] = (mu[s.index("L")] * x + mu[s.index("C")] * (1 - x) - g, "LC_line", x)
    return max(v.values())


def liquid(model, s, a, x, t):
    if model == "SP":
        return sp_terms(s, a, x, t)[0]
    if model == "ideal":
        return R * t * np.log(x)
    if model == "35":
        return state(s, a, x, t, FIXED)[0]
    return model(s, a, x, t)


def point(s, a, x, model="35", kind="table", mode="mixed"):
    def drive(t):
        return phase(s, a, t, liquid(model, s, a, x, t), kind, mode)

    lo, hi = 400.0, 1550.0
    if drive(lo)[0] < 0:
        lo = 260.0
    if drive(lo)[0] < 0 or drive(hi)[0] > 0:
        return float("nan"), "unbracketed", float("nan")
    t = brentq(lambda t: drive(t)[0], lo, hi, xtol=1.0e-8)
    _, winner, y = drive(t)
    return t, winner, y


def metrics(errors):
    e = np.array(errors)
    return float(np.sqrt(np.mean(e * e))), float(np.max(abs(e)))


def assess():
    rows = []
    scores = []
    for model in ["ideal", "SP", "35"]:
        for kind, mode in [
            ("janaf", "pure"),
            ("janaf", "mixed"),
            ("delta", "mixed"),
            ("table", "pure"),
            ("table", "solutions"),
            ("table", "mixed"),
            ("table", "printed"),
            ("table", "rebuild"),
            ("table", "rebuild_print"),
            ("table", "unlimited"),
        ]:
            err = []
            for i, q in enumerate(PHASES):
                s, a = q["system"], q["anion"]
                if model == "SP" and len(s) > 2:
                    continue
                x = composition(q)
                y = float(q["T_K"])
                p, solid, f = point(s, a, x, model, kind, mode)
                drive, who, u = phase(s, a, y, liquid(model, s, a, x, y), kind, mode)
                rows.append(
                    [
                        model,
                        kind,
                        mode,
                        i,
                        s,
                        a,
                        q["source"],
                        y,
                        p,
                        p - y,
                        solid,
                        f,
                        drive,
                        who,
                        u,
                    ]
                )
                err.append(p - y)
            for lab, k in [
                ("F", range(6)),
                ("Cl", range(6, 12)),
                ("pairs", range(12)),
                ("triple", range(12, 19)),
                ("four", [19]),
            ]:
                if model == "SP" and lab in ("triple", "four"):
                    continue
                v = np.array(err)[list(k)]
                worst = k[np.argmax(abs(v))]
                scores.append(
                    [
                        model,
                        kind,
                        mode,
                        lab,
                        len(v),
                        *metrics(v),
                        PHASES[worst]["source"],
                    ]
                )
    save(
        "solid_points",
        "model standard mode index system anion source observed calc error solid y drive_observed solid_observed y_observed",
        rows,
    )
    save("solid_scores", "model standard mode panel n rms peak worst_source", scores)


def bounds():
    table = []
    for kind in ["janaf", "delta", "table"]:
        for idx, q in enumerate(PHASES):
            s, a = q["system"], q["anion"]
            t = float(q["T_K"])
            x = composition(q)
            j = x.argmax()
            if x[j] <= 0.5:
                continue
            for degree in [1, 2, 4, 6]:

                def lower(u):
                    df, shift = costs(s, a, u, kind)
                    return (
                        df[j]
                        + (shift if s[j] == "C" else 0)
                        + R
                        * u
                        * (
                            math.log(x[j])
                            + degree * 0.5 * math.log((2 * x[j] - 1) / x[j] ** 2)
                        )
                    )

                floor = brentq(lower, 300.0, 1550.0) if lower(300) > 0 else None
                table.append(
                    [
                        kind,
                        idx,
                        s,
                        a,
                        q["source"],
                        s[j],
                        x[j],
                        degree,
                        t,
                        lower(t),
                        floor,
                        floor - t if floor else None,
                    ]
                )
    save(
        "floors",
        "standard index system anion source majority fraction degree observed drive floor gap",
        table,
    )


def references():
    table = []
    for a in ("F", "Cl"):
        for c in "LNKC":
            t, h, b, k, e, f = standard(c, a)[:, 0]
            table.append(
                [
                    c,
                    a,
                    t,
                    raw(c, a, t).item(),
                    h - k * t * t - e * t + 2 * f / t,
                    -(2 * k * t + e + 2 * f / t**2),
                ]
            )
    save("reference", "cation anion Tm residual Hfus deltaCp", table)
    rows = []
    for a in ("F", "Cl"):
        for temp in [536.15, 579.15, 600.15, 627.15, 655.15, 752.15]:
            for mode in ["mixed", "printed", "rebuild", "rebuild_print"]:
                x, g = compound(a, temp, mode)
                mu = sp_terms("LC", a, np.array([x, 1 - x]), temp)[0]
                expected = (
                    17950.0 - 23.400 * temp if a == "F" else 16340.0 - 24.519 * temp
                )
                d = mu @ np.array([x, 1 - x]) - g
                rows.append([a, temp, mode, x, g, expected, d, d - expected])
    save(
        "compound_check",
        "anion T mode xLi formation fusion_report fusion_calc discrepancy",
        rows,
    )


if __name__ == "__main__":
    references()
    assess()
    bounds()
