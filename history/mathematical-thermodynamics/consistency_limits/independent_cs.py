"""Audit Lipkina, Ontario Tech (2020), Tables 5.2 and 5.3 and section 5.3."""

import numpy as np
from scipy.optimize import brentq, root
from base27 import INPUTS, R, read, save
import heavy_transfer as ht

NAMES = ("LiF", "CsF", "LiCsF2")
CSDATA = read("lipkina", INPUTS)
X = np.array([1 - float(row["xCs"]) for row in CSDATA])
TS = np.array([float(row["T"]) for row in CSDATA])
CLEAN = np.array([int(row["star"]) == 0 for row in CSDATA])
U = np.array([float(row["u"]) for row in CSDATA])
SIDE = np.array([NAMES.index(row["solid"]) for row in CSDATA])
MASSES = np.array([[float(r[k]) for r in CSDATA] for k in ("Li_mg", "Cs_mg")])
# Nominal natural composition, only for the sensitivity check.
NL, NC = MASSES / np.array([25.938, 151.904])[:, None]
XMASS = NL / (NC + NL)
RATIO = dict(ht.rules())["induction"]
PURE = [1120.9, 976.5]
HEAVY = ("historical", "uniform", "mixed")


def inherited(j, x, name):
    if name == "historical":
        return lambda t: ht.prior(j, x, t)
    assert name in HEAVY
    prior = ht.function(j, x, name == "mixed")

    def at(t):
        base, diff = prior(t)
        return base + RATIO[j] * diff

    return at


def point(j, x, name, law=inherited, solid_shift=None):
    f = law(j, np.asarray(x), name)

    def drive(t):
        g, _, _, gx, _ = f(t)
        d = ht.drives(j, x, t, g, gx)
        if solid_shift is not None:
            d = d + solid_shift(j, t, name)
        return d

    return drive


def crossing(f, m=max, lo=655, hi=1250):
    return brentq(lambda t: m(f(t)), lo, hi)


def invariant(j, name, side, law=inherited, solid_shift=None):
    """Local double saturation near x=.4 or .53. Inspect third phase."""
    start = (0.535, 763.0) if side == 0 else (0.39, 752.0)

    def res(pt):
        x, t = pt
        f = point(j, x, name, law, solid_shift)
        return f(t)[[side, 2]]

    sol = root(res, start, tol=1e-10)
    if not sol.success or max(abs(sol.fun)) > 1e-5:
        raise ArithmeticError(sol)
    x, t = sol.x
    return x, t, point(j, x, name, law, solid_shift)(t)[1 - side]


def rms(x):
    return float(np.mean(np.asarray(x) ** 2) ** 0.5)


def main():
    rows = []
    scores = []
    end = []
    eut = []
    checks = []
    for s, t in enumerate(PURE):
        u = brentq(lambda t: ht.fusion(4, t)[s], 900, 1200)
        end.append([NAMES[s], t, u, u - t, 1.6, ht.fusion(4, t)[s]])
    for name in HEAVY:
        for s in (0, 1):
            xe, te, other = invariant(4, name, s)
            ev = (
                [float(r["lowK"]) for r in CSDATA if r["assignment"] == "eutectic"]
                if s
                else []
            )
            eut.append(
                [
                    name,
                    NAMES[s],
                    xe,
                    te,
                    other,
                    *([te - v for v in ev] if ev else [""] * 3),
                ]
            )
        for tag, xs in [("nominal", X), ("mass", XMASS)]:
            err = []
            for i, (x, t, s, u) in enumerate(zip(xs, TS, SIDE, U)):
                f = point(4, x, name)
                pred = crossing(f)
                resid = pred - t
                err.append(resid)
                d = f(t)
                gap = -d[s]
                dx = brentq(lambda v: point(4, v, name)(t)[s], 0.04, 0.96) - x
                rows.append(
                    [
                        name,
                        tag,
                        CSDATA[i]["point"],
                        x,
                        XMASS[i] - X[i],
                        NAMES[s],
                        int(CLEAN[i]),
                        t,
                        u,
                        pred,
                        NAMES[np.argmax(f(pred))],
                        resid,
                        resid / u,
                        *d,
                        gap,
                        gap / t,
                        np.exp(gap / (R * t)),
                        dx,
                    ]
                )
                # Gap if both temperature and reported-vs-mass variations are allowed.
                if tag == "nominal":
                    g = [
                        -point(4, v, name)(w)[s]
                        for v in (x, XMASS[i])
                        for w in (t - u, t + u)
                    ]
                    checks.append(
                        [name, x, t, gap, min(g), max(g), min(g) / t, max(g) / t]
                    )
            e = np.asarray(err)
            for subset, mask in [
                ("all", np.ones(len(e), bool)),
                ("clean", CLEAN),
                ("LiF", SIDE == 0),
                ("CsF", SIDE == 1),
            ]:
                a = e[mask]
                scores.append(
                    [
                        name,
                        tag,
                        subset,
                        a.size,
                        rms(a),
                        max(abs(a)),
                        np.mean(a),
                        rms(a / U[mask]),
                        max(abs(a / U[mask])),
                        sum(abs(a) > 2 * U[mask]),
                    ]
                )
    save(
        "cs_liquidus",
        "law basis point xLi x_shift observed_solid resolved T u prediction predicted_solid delta scaled D_Li D_Cs D_AB need_J need_J_K activity_ratio shift_x_required",
        rows,
    )
    save("cs_pure", "salt measured computed delta calibration_scale drive", end)
    save("cs_invariant", "law side xLi predicted other_drive e8 e10 e12", eut)
    save(
        "cs_scores",
        "law basis subset count rms max mean rms_scaled max_scaled above2",
        scores,
    )
    save(
        "cs_temp_check",
        "law xLi T need_J min_need max_need min_over_T max_over_T",
        checks,
    )


if __name__ == "__main__":
    main()
