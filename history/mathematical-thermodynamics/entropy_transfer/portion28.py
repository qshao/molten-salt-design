"""Phase fractions in the low-Cs cuts by mass balance and solid support.

For each imposed bulk use the exposed light four-solid equilibrium and
track the region above it. A Newton step solves the equilibrium equations
at many temperatures at once. Retain residuals and excluded phases.
"""

from dataclasses import replace
from itertools import combinations
import numpy as np
from base28 import IN, R, save, read, metrics, SCORE
from vapor_limit import XWT, INL_LO, INL_HI, RANK
from vapor28 import feed, pure, T
from pathscores import MAIN, TERM, at_tie, highest
from path28 import fields, outer
from assembly import MASS
from plane28 import stress, cost, excess, interval, T3, T4, Z
from secondary import series
from phase import MASS as HOST_MASS, ASSAY, NOMINAL

MM = MASS[[0, 1, 2, 4]]
NAMES = ("L", "NL", "KN")
EXACT = feed(XWT)
XROUND = np.array([0.263, 0.105, 0.532, 0.10]) / MM
XROUND /= XROUND.sum()


def solve(c, y, t, phases):
    """Return liquid fraction and the selected solid fractions in moles."""
    idx = [c.phases.index(p) for p in phases]
    t = np.asarray(t)
    n = 4
    r = len(idx)
    P = np.eye(n)[:-1] - np.eye(n)[-1]
    x = np.tile(y, (len(t), 1))
    area = np.zeros((len(t), r))
    if r == 3:
        # The ternary exposure has latent receding Na, Li, K terminal crystals.
        _, z, _ = at_tie(c, "light")
        temp = highest(c.prepare(y), lo=550.0)[0]
        share = np.clip(((temp - t) / (temp - z["t"])), 0.0, 1.0)
        # Cs balance is exact when the compound has been consumed.
        cs = y[-1] / (1 - (1 - y[-1] / z["x"][-1]) * share)
        x = (1 - share[:, None]) * x + share[:, None] * z["x"]
        x[:, :3] *= ((1 - cs) / (1 - x[:, -1]))[:, None]
        x[:, -1] = cs
    m = c.model
    ii = np.eye(4)
    for _ in range(17):
        b = m.build(x, True)
        d, s, h = c.prepare(x)(t, True)
        A = s[:, idx]
        W = A - x[:, None, :]
        balance = x - y + (area[..., None] * W).sum(axis=1)
        residual = np.maximum(
            np.max(abs(balance), axis=1), np.max(abs(d[:, idx]), axis=1) / 1.0e4
        )
        if residual.max() < 1.0e-10:
            break
        H = (
            np.einsum("i...,i...kl->...kl", fields(m, t)[0], b.hess)
            + b.chain.calc(t)[2]
        )
        rt = R * t
        H += rt[:, None, None] * ii / x[:, None, :]
        hp = H @ P.T
        j1 = np.concatenate((W @ hp, np.zeros((len(t), r, r))), axis=2)
        jac = (1 - area.sum(axis=-1))[:, None, None] * P.T
        for j, name in enumerate(phases):
            if len(name) == 1:
                continue
            a = {"NL": 0, "KN": 1}[name]
            du = ii[a] - ii[a + 1]
            p = A[:, j, a]
            jac += outer(du, du @ hp) * (area[:, j] * p * (1 - p) / rt)[:, None, None]
        j2 = np.concatenate((jac[:, :-1], W[:, :, :-1].transpose(0, 2, 1)), axis=-1)
        J = np.concatenate((j1, j2), axis=1)
        b0 = -np.column_stack((d[:, idx], balance[:, :-1]))
        z = np.linalg.solve(J, b0[..., None])[..., 0]
        dx = z[:, :3] @ P
        step = np.minimum(1.0, 0.75 / np.maximum(0.0001, (-dx / x).max(axis=1)))
        x += step[:, None] * dx
        area += step[:, None] * z[:, 3:]
    liq = 1 - area.sum(axis=1)
    ok = (
        (residual < 1.0e-8)
        & (area.min(axis=1) >= -1.0e-8)
        & (liq >= 0)
        & (np.max(d, axis=-1) < 0.00001)
    )
    return ok, x, liq, area, A, residual, np.max(d, axis=1), b.curvature(t)


def trace(c, y, temp):
    labels, z, status = at_tie(c, "light")
    assert status == "ok" and z["kind"] == "eutectic"
    amount = np.linalg.solve(z["solids"].T, y)
    assert np.min(amount) > 0
    ratio = amount / z["amounts"]
    assert labels[ratio.argmin()] == "LC"
    hot = highest(c.prepare(y), lo=550.0, scan=True)[0]
    temp = np.unique(np.r_[temp, z["t"] + 0.0001, hot - 0.0001])
    temp = temp[(temp > z["t"]) & (temp < hot)]
    solved = {}
    # Below the first arrest there is no liquid. Test all relevant subsets in order.
    for p in [
        *combinations(NAMES, 3),
        ("NL", "KN"),
        ("L", "KN"),
        ("L", "NL"),
        ("NL",),
        ("KN",),
        ("L",),
    ]:
        if not len(temp):
            break
        ok, x, liq, a, A, r, d, km = solve(c, y, temp, p)
        for i in np.where(ok)[0]:
            mass = liq[i] * (x[i] @ MM) / (y @ MM)
            solids = [a[i, p.index(k)] if k in p else 0 for k in NAMES]
            solved[temp[i]] = [
                temp[i],
                "+".join(p),
                liq[i],
                mass,
                *solids,
                *x[i],
                r[i],
                d[i],
                km[i],
            ]
        temp = temp[~ok]
    if len(temp) > 0:
        raise ValueError(("missed", y, temp))
    ans = np.array([solved[t][2] for t in sorted(solved)])
    low_amount = ratio.min()
    assert abs(ans[0] - low_amount) < 0.0001
    assert abs(ans[-1] - 1.0) < 0.0001
    return z["t"], hot, low_amount, solved


def main():
    a = read("inl", IN)
    check = []
    for name in ("onset", "endset"):
        rate = np.array([float(row["rate"]) for row in a[1:]])
        y = np.array([float(row[name]) for row in a[1:]])
        g = np.linalg.pinv(np.column_stack((np.ones(len(rate)), rate)))
        pred = g[0] @ y
        check.append(
            [name, float(a[0][name]), pred, pred - float(a[0][name]), g[1] @ y, *g[0]]
        )
    save("inl_intercept", "kind printed recalculated delta slope a b c d", check)
    raw = []
    comp = []
    for r in [TERM, "off", RANK, "large:optical:shell", "born"]:
        q = replace(MAIN, response=r)
        c = q.crust("LNKC")
        for key, y in [
            ("INL", EXACT),
            ("wt", XROUND),
            ("S6", feed(0.10)),
            ("S6_3", feed(0.03)),
        ]:
            t = [INL_LO, INL_HI, 648.15, 658.15, T4, 729.5, 716.0, 725.5]
            if key == "INL" or (key == "S6" and r == TERM):
                t.extend(np.arange(590.0, 751.0))
            low, high, start, solved = trace(c, y, t)

            def frac(temp):
                return (
                    solved[temp][2:4]
                    if temp in solved
                    else ([1.0, 1.0] if temp >= high else [0.0, 0.0])
                )

            vv = [solved[u] for u in sorted(solved)]
            dm = np.diff([v[2] for v in vv])
            for row in vv:
                raw.append([r, key, *row])
            comp.append(
                [
                    r,
                    key,
                    *y,
                    low,
                    high,
                    start,
                    low - INL_LO,
                    high - INL_HI,
                    *frac(INL_LO),
                    *frac(INL_HI),
                    min(dm),
                    sum(dm < 0),
                ]
            )
    save(
        "portion",
        "response basis T phases liquid mass_liq L NL KN Li Na K Cs resid spill k",
        raw,
    )
    save(
        "inl_result",
        "response basis Li Na K Cs low high start err_lo err_hi n_lo m_lo n_hi m_hi min_delta decreases",
        comp,
    )
    others()


def others():
    tests = []
    ratios = []
    for name in [TERM, "off", "born", RANK, "large:optical:shell"]:
        q = replace(MAIN, response=name)
        c = q.crust("LNKC")
        for t in (INL_LO, 659.15, T4):
            for h in [12000.0, 18000.0, 25000.0, 40000.0]:
                d, a, p, req, _ = stress(c, t, T3, h)
                model = excess(c.model, t, np.array([p]))[1][0]
                w = cost(c, t)
                v = interval(c, t, T3, h, w[2], Z)
                ratios.append([name, t, h, d, p, req, model, w[0], min(w[4]), *v])
        for kind, mult in [
            ("piecewise", 2),
            ("piecewise", 1),
            ("first", 2),
            ("thesis", 0),
        ]:
            v, w = pure(T, kind)
            for f in [0.01, 0.03, 0.043, 0.05, 0.1, 0.15]:
                x = feed(f)
                z = c.model.build(x).partials(T)[0, -1]
                a = f * np.exp(z / (R * T))
                tests.append(
                    [
                        name,
                        kind,
                        mult,
                        f,
                        z,
                        a,
                        v,
                        w,
                        v * a,
                        mult * w * a * a,
                        v * a + mult * w * a * a,
                    ]
                )
    save(
        "table_insertion",
        "response T Hmax delta zstar need model gap3 gap4 witness lift T3min Hmin",
        ratios,
    )
    save(
        "table_vapor",
        "response standard mult xCs mu gamma_times_x P1 P2 monomer dimer p",
        tests,
    )
    cp = []
    cpdata = []
    for scope in ("pair", "bath"):
        for gate in ("trace", "dipole", "fixed"):
            c = replace(MAIN, gate=gate, scope=scope).crust("LNK")
            for basis, x in [("nominal", NOMINAL), ("assay", ASSAY)]:
                hot = highest(c.prepare(x), lo=550.0)[0]
                b = c.model.build(x)
                for sample, a, t, y, w in series():
                    calc = (
                        b.bulk(a)[2]
                        if np.all(a == t)
                        else (b.bulk(t)[1] - b.bulk(a)[1]) / (t - a)
                    )
                    val = (calc + x @ c.model.cp(c.ref)) / (x @ HOST_MASS)
                    e = val - y
                    cpdata.extend(
                        [scope, gate, basis, sample, lo, hi, v, p, s, err]
                        for lo, hi, v, p, s, err in zip(a, t, y, val, w, e, strict=True)
                    )
                    cp.append(
                        [
                            scope,
                            gate,
                            basis,
                            sample,
                            len(y),
                            val.mean(),
                            y.mean(),
                            *metrics(e),
                            np.max(abs(e / w)),
                            sum(abs(e) > 0.1 * y),
                            sum(a < hot),
                        ]
                    )
    save(
        "external_heat",
        "scope gate basis series n predicted observed " + SCORE + " max_z over10 below",
        cp,
    )
    save("external_readings", "scope gate basis series low high y pred w err", cpdata)


if __name__ == "__main__":
    main()
