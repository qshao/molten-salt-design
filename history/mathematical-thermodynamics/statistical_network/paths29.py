"""Equilibrium paths adapted from pathscores and portion28 for analytic node Hessians."""

from dataclasses import replace
from itertools import combinations
import numpy as np
from base29 import R, save, metrics
from nodes29 import NETS
from benchmark import ALL, pressure
from pathscores import (
    N,
    PARAMS,
    CENTER,
    at_tie,
    START,
    highest,
    ASSAY,
    DROP,
    data,
    groups,
    T,
    U,
    feed,
    pure,
)
from portion28 import NAMES, MM, EXACT, outer, NOMINAL, series, HOST_MASS
from melting28 import energetic


def batch(q, k):
    c = q.crust(k)
    m = replace(
        c.model, parent=replace(c.model.parent, par=tuple(p.ravel() for p in PARAMS))
    )
    return replace(c, model=m)


def tie(q, k):
    """Simultaneous equilibrium roots for 441 fixed parameter vectors.

    Use a tangent-plane Newton iteration with the full matrix of derivatives.
    The starting iterate is the solution with the center parameters.
    """
    central = q.crust(k)
    c = batch(q, k)
    labels, z, status = at_tie(central, START[k][0][0])
    assert status == "ok" and z["kind"] == "eutectic"
    idx = [c.phases.index(p) for p in labels]
    m = c.model
    n = len(k)
    x = np.tile(z["x"], (N, 1))
    t = np.full(N, z["t"])
    v = np.eye(n)[:-1] - np.eye(n)[-1]
    for _ in range(8):
        d, s, h = c.prepare(x)(t, True)
        a = d[:, idx]
        if np.max(abs(a)) < 5.0e-7:
            break
        b = m.build(x, True)
        hess = b.hessian(t)
        hess += R * t[:, None, None] * np.eye(n) / x[:, None, :]
        dx = (s[:, idx] - x[:, None, :]) @ hess @ v.T
        dt = (a - h[:, idx]) / t[:, None]
        delta = np.linalg.solve(
            np.concatenate((dx, dt[..., None]), axis=-1), -a[..., None]
        )[..., 0]
        x += delta[:, :-1] @ v
        t += delta[:, -1]
    assert abs(a).max() < 5.0e-7 and d.max() < 5.0e-7
    amt = np.linalg.solve(s[:, idx].swapaxes(1, 2), x[..., None])[..., 0]
    assert amt.min() > 0.0
    np.testing.assert_allclose(t[CENTER], z["t"], atol=1.0e-7, rtol=0.0)
    return x, t, (amt * h[:, idx]).sum(axis=-1), np.max(abs(a), axis=-1)


def host(q):
    m = q.crust("LNK").model
    a = replace(m, parent=replace(m.parent, par=PARAMS))

    def edge(x):
        return np.stack((x, np.zeros_like(x), 1 - x), axis=-1)

    def h(x, t):
        return a.build(edge(x)).bulk(t)[1]

    native = []
    blocks = []
    for t, (x, y, w) in data().items():
        e = h(x, float(t)) - y
        native.append(e)
        blocks.append(e / w)
    v, lo, hi, y, w = np.array(DROP).T
    sec = (h(v, hi) - h(v, lo)) / (hi - lo)
    blocks.append((sec + edge(v) @ m.cp("SP") - y) / w)
    x, t, f, res = tie(q, "LNK")
    c = batch(q, "LNK")
    high = highest(
        c.prepare(np.tile(ASSAY, (N, 1))), lo=np.full(N, 600.0), hi=np.full(N, 900.0)
    )[0]
    blocks.extend([((high - 749.05) / 2.1)[:, None], ((f - 18180.0) / 630.0)[:, None]])
    z = np.column_stack(blocks)
    np.testing.assert_allclose(
        z[CENTER], [(u - y) / w for _, _, y, u, w in groups(q, "kohler")], atol=5.0e-7
    )
    gmax = np.max(np.stack([np.mean(b * b, axis=-1) ** 0.5 for b in blocks]), axis=0)
    j = np.column_stack(native)
    v = np.sort(abs(z), axis=1)[:, ::-1]
    safe = (gmax <= 1) & (v[:, 0] <= 2) & (v[:, 1] <= 1.5)
    return np.column_stack(
        (
            np.mean(z * z, axis=1) ** 0.5,
            v[:, 0],
            v[:, 1],
            v[:, :3].mean(axis=1),
            gmax,
            (v > 1).sum(axis=1),
            (v > 1.5).sum(axis=1),
            (v > 2).sum(axis=1),
            safe.astype(int),
            np.mean(j * j, axis=1) ** 0.5,
            abs(j).max(axis=1),
            x,
            t,
            f,
            high,
            res,
        )
    ), z


def phase(q):
    x, t, h, res = tie(q, "LNKC")
    c = batch(q, "LNKC")
    y = np.tile(feed(0.10), (N, 1))
    hot = highest(c.prepare(y), lo=np.full(N, 650.0), hi=np.full(N, 820.0))[0]
    y = np.tile(feed(U), (N, 1))
    mu = c.model.build(y).partials(np.full(N, T))[0, :, -1]
    a, b = pure(T)
    z = U * np.exp(mu / (R * T))
    p = a * z + 2 * b * z * z
    np.testing.assert_allclose(p[CENTER], pressure(q.crust("LNKC"))[1], atol=1.0e-9)
    return np.column_stack((x, t, h, hot, mu, p, res))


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
        H = b.hessian(t)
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
    moments = []
    events = []
    stress = []
    raw = []
    ext = []
    for name, q in ALL.items():
        c = q.crust("LNKC")
        m = q.crust("LNK").model
        for lab, x in [("nominal", NOMINAL), ("assay", ASSAY)]:
            b = m.build(x)
            for tag, lo, hi, y, w in series():
                if tag.startswith("sim"):
                    continue
                if np.all(hi == lo):
                    cv = b.bulk(lo)[2]
                else:
                    cv = (b.bulk(hi)[1] - b.bulk(lo)[1]) / (hi - lo)
                pred = (cv + x @ m.cp("SP")) / (x @ HOST_MASS)
                ext.append(
                    [
                        name,
                        lab,
                        tag,
                        len(y),
                        pred.mean(),
                        y.mean(),
                        *metrics(pred - y)[::4],
                        sum(abs(pred - y) > 0.1 * y),
                    ]
                )
        if name not in NETS:
            continue
        h = host(q)[0]
        f = phase(q)
        ok = h[:, 8] == 1
        low, hi, p = f[:, 4], f[:, -4], f[:, -2]
        a = abs(hi - 729.5) <= 3.0
        b = abs(p - 0.52) <= 0.018
        stress.append(
            [
                name,
                ok.sum(),
                a.sum(),
                b.sum(),
                (a & b & ok).sum(),
                h[:, 1].max(),
                low.min(),
                low.max(),
                hi.min(),
                hi.max(),
                p.min(),
                p.max(),
            ]
        )
        raw.extend(
            [name, i, h[i, 0], h[i, 1], int(ok[i]), low[i], hi[i], p[i]]
            for i in range(N)
        )
        if name not in ("fixed", "free", "conserve", "conserve_strain"):
            continue
        for key, x, temp in [
            ("INL", EXACT, 651.75),
            ("XRD", feed(0.05), 716.0),
            ("S6_05", feed(0.05), 660.8),
            ("S6_10", feed(0.1), 663.3),
        ]:
            lt, hot, m0, sol = trace(c, x, np.r_[np.arange(645.0, 728.0, 2.0), temp])
            ts = np.array(sorted(sol))
            res = [sol[r] for r in ts]
            vf = np.array([a[2] for a in res])
            xs = np.array([a[7:11] for a in res])
            ss = np.array([a[4:7] for a in res])
            e = energetic(c, x, ts, xs, vf, ss)
            for i, r in enumerate(res):
                moments.append([name, key, *r, e[i, -2], e[i, -1]])
            j = list(ts).index(temp)
            events.append(
                [
                    name,
                    key,
                    lt,
                    hot,
                    m0,
                    e[0, -2],
                    temp,
                    res[j][1],
                    vf[j],
                    res[j][3],
                    e[j, -2],
                    e[j, -1],
                    min(a[-1] for a in res),
                ]
            )
    save("external", "model batch data n predicted measured rms peak over10", ext)
    save("paths", "name id rms peak host onset hot pressure", raw)
    save(
        "robust",
        "name host hot pressure joint worst minLow maxLow minHot maxHot minP maxP",
        stress,
    )
    save(
        "events",
        "name batch onset hot jump heat T left mole mass early remaining minK",
        events,
    )
    save(
        "melt",
        "name batch T solids mole mass L NL KN Li Na K Cs residual spill k early remaining",
        moments,
    )


if __name__ == "__main__":
    main()
