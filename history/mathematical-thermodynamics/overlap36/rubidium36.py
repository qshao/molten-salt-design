"""Frozen transfer to Rb with independent evaluation of the selected laws.

No Rb-containing targets participate in searches through S. Rb salts are
ordered LR, NR, KR, RC for plots and calculations with x the first fraction.
"""

from functools import lru_cache
from itertools import combinations
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit
from ladder35 import (
    R,
    EH,
    BOHR,
    RADIUS,
    PARAMS,
    CODE,
    ANIONS,
    pure,
    save,
    read,
    balance,
)
from solids36 import raw, trans, SP, solid_max, metrics
from cage36 import A_CATION, N_ANION, N_CATION, M, tangent
from events36 import solids
from validation36 import weighted_slope
from orientation36 import center
from smooth36 import activate
from multi36 import value

Rb = "R"
ORDER = CODE + "R"
PAIRS = ["LR", "NR", "KR", "RC"]
MODELS = ["S", "J", "W", "35", "ideal", "SP"]
SP_R = {(r["s"], r["a"]): r for r in read("rb_sp", "inputs")}
FUSION = {
    r["salt"][2:]: np.array([float(r[k]) for k in ("tm", "a", "b", "c", "e", "f")])
    for r in read("rb_fusion", "inputs")
}


def fusion(a, t):
    _, h, b, c, e, f = FUSION[a]
    return h + t * (b + c * t + e * np.log(t)) + f / t


def reference(a):
    t, h, b, c, e, f = FUSION[a]
    heat = h - c * t * t - e * t + 2 * f / t
    cp = -2 * c * t - e - 2 * f / t**2
    return t, heat, cp


@lru_cache(None)
def polar(s, a, r=0.0, alpha=8.4):
    idx = [ORDER.index(k) for k in s]
    rad, pol = PARAMS[a]
    if isinstance(r, tuple):
        if len(r) != 10:
            raise ValueError("expected ten descriptor offsets")
        v = np.append(RADIUS + r[:4], 1.52 + r[9])[idx]
        rad += r[4 + ANIONS.index(a)]
        pol *= 1 + r[6]
        madelung, exponent = M * (1 + r[7]), r[8]
    else:
        v = np.append(RADIUS, 1.52 + r)[idx]
        madelung, exponent = M, 0
    d = (v + rad) / BOHR
    n = (np.append(N_CATION, 10.0)[idx] + N_ANION[a]) / 2.0
    k = EH * madelung * (n + exponent - 1) / (6 * d**3)
    beta = 12 * pol * np.append(A_CATION, alpha)[idx] / d**6
    assert np.max(beta) < 1.0
    A = (d[:, None] - d[None, :]) ** 2 / (1 / k[:, None] + 1 / k[None, :])
    p = EH * pol * 0.5 * (d[:, None] ** -2 - d[None, :] ** -2) ** 2
    u = np.array(
        [reference(a) if j == "R" else [q.item() for q in pure(j, a)] for j in s]
    )
    tm, h, _ = u.T
    return d, k, beta, A, p, tm, h


@lru_cache(None)
def state_args(s, a, m, r=0.0, alpha=8.4):
    d, k, beta, A, p, tm, h = polar(s, a, r, alpha)
    t = 0.5 * (tm[:, None] + tm[None, :])
    H = 0.5 * (h[:, None] + h[None, :])
    b = 6 * p
    if m != "W":
        b = b / (1 - 0.5 * (beta[:, None] + beta[None, :]))
    share = 1 / 3 if m == "W" else 1 / 6
    power = 12 if m == "S" else 0
    locked = activate(np.maximum(b - A, 0.0) / (R * t), power)
    large = activate(p / (R * t), power)
    if m == "W":
        locked = np.ones_like(large)
        chi = 0.0 * A
    elif m == "S":
        chi = -large * np.log(locked / 6 + 2 * (1 - locked))
    elif m == "J":
        chi = large * (locked * np.log(6) - (1 - locked) * np.log(2))
    else:
        raise ValueError(m)
    mid = activate(A / H, power)
    w0 = (1 - large) * (1 - mid) + large * locked
    w1 = (1 - large) * mid
    w2 = large * (1 - locked)
    pieces = [
        (6 * w0, A / 6, np.log(2)),
        (w1, A, 6 * np.log(2)),
        (w2, A if m == "S" else b, 6 * np.log(5)),
    ]
    return d, k, share, A * (1 - share) - b, pieces, chi


def mixed(s, a, x, t, m, r=0.0, alpha=8.4, full=True):
    x = np.asarray(x)
    rt = R * t
    if m == "ideal":
        return rt * np.log(x), 0.0, 0.0, 0.0, 1.0
    if m == "SP":
        return assessment(s, a, x, t)
    if m == "35":
        return prior(s, a, x, t, r)
    d, k, share, w, args, chi = state_args(s, a, m, r, alpha)
    q = k @ x
    v = d - (x @ (k * d)) / q
    local = 0.5 * share * k * v * v
    if full:
        g, h, c = map(sum, zip(*[center(t, *part) for part in args]))
    else:
        g = sum(center(t, *part, False) for part in args)
    W = w + g + rt * chi
    a1 = W @ x
    mu = rt * np.log(x) + a1 - 0.5 * x @ a1 + local
    if not full:
        return (mu,)
    ge = 0.5 * x @ a1 + x @ local
    he = 0.5 * x @ (w + h) @ x + x @ local
    cp = 0.5 * x @ c @ x
    D = tangent(x)
    hessian = W - share * np.outer(k * v, k * v) / q
    curv = 1 + np.linalg.eigvalsh(D.T @ hessian @ D)[0] / rt if len(x) > 1 else np.nan
    return mu, ge, he, cp, curv


def prior(s, a, x, t, r=0.0):
    d, k, beta, A, p, *_ = polar(s, a, r)
    ind = EH * PARAMS[a][1] * 0.5 / d**4
    b = EH * (1 / d[:, None] + 1 / d[None, :] - 4 / (d[:, None] + d[None, :]))
    np.fill_diagonal(b, 0.0)
    screen = -b * b / np.where(b + p > 0, b + p, 1.0)
    u = -(ind[None, :] + ind[:, None]) / 6 + np.where(b > 2 * p, screen, -b)
    odds = -u / (R * t) - np.log(5)
    z = np.logaddexp(0.0, odds)
    w = z.diagonal()
    b, m = balance(x, np.exp(z - 0.5 * (w[:, None] + w[None, :])))
    mu = R * t * np.log(b)
    h = u * expit(odds)
    return (
        mu,
        mu @ x - R * t * (x @ np.log(x)),
        0.5 * ((m * h).sum() - x @ h.diagonal()),
        np.nan,
        np.nan,
    )


def assessment(s, a, x, t):
    # Smooth Muggianu extension of the published binary correlations for G,H.
    E = 0.0
    H = 0.0
    grad = np.zeros_like(x)
    for i, j in combinations(range(len(s)), 2):
        name = s[i] + s[j]
        if Rb in name:
            if name not in PAIRS:
                name = name[::-1]
                i, j = j, i
            q = SP_R[name, a]
            h0, h1, h2, s0, s1, s2 = [
                float(q[k]) for k in ("h0", "h1", "h2", "s0", "s1", "s2")
            ]
            i, j = j, i  # independent variable always second, per rb_sp.csv
        else:
            if (name, a) not in SP:
                name = name[::-1]
                i, j = j, i
            q = SP[name, a]
            h0, h1, h2, b, s0, s1 = [
                float(q[k]) for k in ("h0", "h1", "h2", "h12", "s0", "s1")
            ]
            h1 += b
            h2 -= b
            s2 = 0.0
            if s[i] != q["x"]:
                i, j = j, i
        u = (1 + x[i] - x[j]) / 2.0
        h = h0 + h1 * u + h2 * u**2
        g = h - t * (s0 + s1 * u + s2 * u * u)
        E += x[i] * x[j] * g
        H += x[i] * x[j] * h
        v = 0.5 * x[i] * x[j] * (h1 + 2 * h2 * u - t * (s1 + 2 * s2 * u))
        grad[i] += x[j] * g + v
        grad[j] += x[i] * g - v
    return R * t * np.log(x) + grad + E - x @ grad, E, H, 0.0, np.nan


def drives(s, a, mu, t, mode="mixed", fractions=None):
    """Optionally record the first-component fraction for each solid."""
    reduced = s.replace("R", "")
    out = {}
    if reduced:
        ordinary = np.array([mu[s.index(k)] for k in reduced])
        for lab, (val, comp) in solids(reduced, a, ordinary, t).items():
            if len(lab) == 1 or mode != "pure":
                out[lab] = val
                if fractions is not None:
                    fractions[lab] = comp[0] if s[0] != "R" else 0.0
    if "R" not in s:
        return out
    j = s.index("R")
    out["R"] = mu[j] + fusion(a, t)
    if fractions is not None:
        fractions["R"] = float(j == 0)
    if mode == "pure":
        return out
    for i, c in enumerate(s):
        if c == "R":
            continue
        if c == "L":
            if mode != "exclude":
                f = -18811 + 14.093 * t if a == "F" else -13445 + 10.492 * t
                out["LR"] = 0.5 * (mu[i] + mu[j]) - f
                if fractions is not None:
                    fractions["LR"] = 0.5 * float(s[0] in "LR")
        elif c == "N":
            if a == "Cl":
                for x, y, h, cap in (
                    ("N", "R", 31027.0, 0.02),
                    ("R", "N", 18325.0, 0.07),
                ):
                    val, frac = solid_max(
                        out[x],
                        out[y] - h,
                        t,
                        0.0,
                        0.0,
                        cap if mode != "no_cap" else 1.0,
                    )
                    out[x + "+" + y] = val
                    if fractions is not None:
                        fractions[x + "+" + y] = (1 - frac) * (s[0] == x) + frac * (
                            s[0] == y
                        )
        else:
            strength = {
                ("F", "K"): 2500.0,
                ("F", "C"): 2000.0,
                ("Cl", "K"): 1500.0,
                ("Cl", "C"): 2500.0,
            }[a, c]
            base = out[c] - (max(0.0, trans(t)) if a == "Cl" and c == "C" else 0.0)
            val, frac = solid_max(base, out["R"], t, strength, 0.0)
            out[c + "+R"] = val
            if fractions is not None:
                fractions[c + "+R"] = (1 - frac) * (s[0] == c) + frac * (s[0] == "R")
    return out


def boundary(s, a, x, m, r=0.0, alpha=8.4, mode="mixed"):
    def dr(t):
        v = drives(s, a, mixed(s, a, x, t, m, r, alpha, False)[0], t, mode)
        return max((u, k) for k, u in v.items())

    if dr(260.0)[0] < 0 or dr(1550.0)[0] > 0:
        return np.nan, "unbracketed"
    t = brentq(lambda t: dr(t)[0], 260.0, 1550.0, xtol=1.0e-8)
    return t, dr(t)[1]


def markers():
    axes = {(r["system"], r["anion"]): r for r in read("rb_axis", "inputs")}
    axes.update(
        {
            (r["system"], "F"): dict(r, high=r["thi"], low=r["tlo"])
            for r in read("sp_axes", "inputs")
            if "R" in r["system"]
        }
    )

    def item(s, a, x, y, src):
        axis = axes[s, a]
        left, r, t, b, hi, lo = [
            float(axis[k]) for k in ("left", "right", "top", "bottom", "high", "low")
        ]
        u = value(x, left, r, 3.0)
        v = 273.15 + lo + (hi - lo) * value(y, b, t, 3.0)
        if axis["axis"] != s[0]:
            u = 1 - u[[0, 2, 1]]
        return s, a, u, v, src

    for q in read("heavy_phase", "inputs"):
        if q["j"] == "3":
            yield item("LR", "F", q["col"], q["row"], q["reference"])
    for q in read("sp_pixels", "inputs"):
        s = q["system"]
        if "R" in s and q["event"] == "upper":
            yield item(s, "F", q["x"], q["y"], axes[s, "F"]["ref"])
    for q in read("rb_chloride", "inputs"):
        yield item(q["system"], "Cl", q["px"], q["py"], q["ref"])


def phases():
    for q in read("rb_phase", "inputs"):
        x = np.array([float(v) for v in q["x"].split("/")])
        if len(x) == 1:
            x = np.r_[x, 1 - x[0]]
        yield (
            q["s"],
            q["a"],
            x,
            float(q["T_C"]) + 273.15,
            q["id"],
            q["role"],
            q["width"],
        )
    for q in read("ternary", "inputs"):
        if "R" in q["sys"] and "Dergunov" not in q["source"]:
            yield (
                q["sys"],
                "F",
                np.array([float(q[c]) for c in "abc"]),
                float(q["T"]),
                q["source"],
                "other",
                q["width"],
            )


def hit(m):
    s = "LR"
    a = "F"
    x = np.array([0.5, 0.5])
    p = read("kaylor", "inputs")
    temp, heat = np.array(
        [
            [float(q["T"]), 4.184 * float(q["H_cal_mol"])]
            for q in p
            if q["phase"] == "liquid"
        ]
    ).T
    slope = np.polyfit(temp, heat, 1)[0]
    base = 0.5 * (64.183 + slope)
    row = next(q for q in read("printed_slopes", "inputs") if q["j"] == "3")
    target, width = float(row["Cp"]), float(row["scale"])
    t, sd = np.array(
        [
            [float(q["T"]), float(q["sd"])]
            for q in read("beilmann", "inputs")
            if q["j"] == "3"
        ]
    ).T
    enthalpy = np.array([mixed(s, a, x, y, m)[2] for y in t])
    y = weighted_slope(t, base * t + enthalpy, 1 / sd**2)
    return [m, slope, base, y, target, width, y - target, (y - target) / width]


def aggregate(m, items):
    out = []
    for group in sorted(set(q[0] for q in items)):
        sub = [q for q in items if q[0] == group]
        for a in ["F", "Cl", "both"]:
            rows = [q for q in sub if q[2] == a or a == "both"]
            if not rows:
                continue
            err = np.array([v[-1] for v in rows])
            keys = np.array([v[1] + v[2] for v in rows])
            kinds = np.unique(keys)
            rms = np.sqrt(np.mean([np.mean(err[keys == k] ** 2) for k in kinds]))
            above = rows[abs(err).argmax()]
            out.append(
                [
                    m,
                    group,
                    a,
                    len(rows),
                    len(kinds),
                    rms,
                    *metrics(err),
                    above[1] + above[2],
                    above[3],
                    above[-1],
                ]
            )
    return out


def tests():
    summary = []
    temps = []
    profiles = []
    heat = []
    details = []
    cp = []
    decisions = []
    for m in MODELS:
        cp.append(hit(m))
        rec = []
        for s, a, x, t, ref, role, width in phases():
            v, k = boundary(s, a, x, m)
            temps.append([m, s, a, ref, role, t, width, v, v - t, k])
            rec.append([role, s, a, ref, v - t])
        for s, a, u, v, source in markers():
            sols = [boundary(s, a, np.array([z, 1 - z]), m) for z in u]
            p, k = sols[0]
            error = p - v[0]
            gap = min(max(0.0, r - v[2], v[1] - r) for r, _ in sols)
            if not all(np.isfinite(r) for r, _ in sols):
                gap = np.nan
            profiles.append([m, s, a, source, *u, *v, p, k, error, gap])
            rec.append(["curve", s, a, u[0], error])
            rec.append(["graph_gap", s, a, u[0], gap])
        for (s, a), q in SP_R.items():
            if m in ["S", "W", "J"]:
                d, k, eta, w, parts, sc = state_args(s, a, m)
                w0, w1, w2 = [v[0][0, 1] for v in parts]
                decisions.append(
                    [
                        m,
                        s,
                        a,
                        w0 / 6,
                        w1,
                        w2,
                        sc[0, 1],
                        *mixed(s, a, [0.5, 0.5], 1000.0, m)[1:],
                    ]
                )
            if not q["Tcal"]:
                continue
            t = float(q["Tcal"])
            for v in np.arange(1, 20) * 0.05:
                x = np.array([v, 1 - v])
                r = assessment(s, a, x, t)[2]
                h = mixed(s, a, x, t, m)[2]
                heat.append([m, s, a, v, t, r, h, h - r])
                rec.append(["heat", s, a, v, h - r])
        summary += aggregate(m, rec)
        for a in ANIONS:
            for s in PAIRS:
                for what in ["curve", "heat"]:
                    v = [q[-1] for q in rec if q[:3] == [what, s, a]]
                    if v:
                        details.append([m, s, a, what, len(v), *metrics(v)])
    save(
        "rb_temperatures",
        "law system anion id role target width predicted error solid",
        temps,
    )
    save(
        "rb_markers",
        "law system anion source x xlo xhi target low high predicted solid error gap",
        profiles,
    )
    save("rb_heat", "law system anion x T assessment predicted error", heat)
    save(
        "rb_capacity", "law RbF background predicted target width error normalized", cp
    )
    save("rb_individual", "law system anion group n rms peak", details)
    save(
        "rb_scores",
        "law group anion n systems balanced rms peak worst id error",
        summary,
    )
    save(
        "rb_decisions",
        "law system anion weak concerted high penalty G H Cp curvature",
        decisions,
    )
    save(
        "rb_reference",
        "anion Tm Hfus dCp residual",
        [[a, *reference(a), fusion(a, reference(a)[0])] for a in ANIONS],
    )


def shape(task):
    m, s, a = task
    u = np.linspace(0, 1, 501)

    def fun(z):
        if z in (0, 1):
            k = s[0] if z else s[1]
            return brentq(
                lambda T: fusion(a, T) if k == "R" else raw(k, a, T).item(), 700, 1400
            ), k
        return boundary(s, a, [z, 1 - z], m)

    yy = [fun(z) for z in u]
    t = np.array([q[0] for q in yy])
    w = np.diff(t)
    idx = np.where(w[1:] * w[:-1] < 0)[0] + 1
    turns = []
    for j in idx:
        sign = np.sign(w[j])
        q = minimize_scalar(
            lambda r: fun(r)[0] * sign,
            bounds=(u[j - 1], u[j + 1]),
            method="bounded",
            options={"xatol": 1.0e-10},
        )
        turns.append((q.fun * sign, q.x, "min" if sign == 1 else "max"))
    val, xmin, kind = min([*turns, (t[0], 0.0, "end"), (t[-1], 1.0, "end")])
    kinks = sum(yy[i][1] != yy[i - 1][1] for i in range(2, len(yy) - 1))
    if not np.isfinite(t).all():
        val, xmin, kind = np.nan, np.nan, "incomplete"
        kinks = np.nan
    return (
        [m, s, a, len(idx), kinks, val, xmin, kind],
        [[m, s, a, x, kind, v] for v, x, kind in turns],
        [[m, s, a, x, *q] for x, q in zip(u, yy)],
    )


def sensitivity():
    rows = []
    for m in ["S", "J", "W"]:
        for r, p in [(0, 8.4), (-0.01, 8.4), (0.01, 8.4), (0, 7.56), (0, 9.24)]:
            rec = []
            for s, a, u, t, src in markers():
                pred, who = boundary(s, a, [u[0], 1 - u[0]], m, r, p)
                rec.append(["curve", s, a, u[0], pred - t[0]])
            for s, a, x, t, ref, role, width in phases():
                pred, who = boundary(s, a, x, m, r, p)
                rec.append([role, s, a, ref, pred - t])
            rows.extend([[r, p, *v] for v in aggregate(m, rec)])
    save(
        "rb_sensitivity",
        "shift polar law group anion n systems balanced rms peak worst id error",
        rows,
    )


def main():
    import os
    from itertools import product
    from multiprocessing import Pool

    tests()
    with Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        result = pool.map(shape, product(MODELS, PAIRS, ANIONS))
    save(
        "rb_shape",
        "law system anion turns changes Tmin xmin kind",
        [a for a, b, c in result],
    )
    save("rb_turns", "law system anion x type T", [v for a, b, c in result for v in b])
    save("rb_grid", "law system anion x T solid", [v for a, b, c in result for v in c])
    sensitivity()


if __name__ == "__main__":
    main()
