"""Follow the low-branch four-phase arrest into the liquid region."""

import numpy as np
from itertools import combinations
from scipy.optimize import root
from dataclasses import replace
from models31 import ALL, EXACT, feed, at_tie, highest, change, save, R, HERE
from portion28 import MM
from plane28 import plane
from phase_reference import fusion
from bench30 import errors
import csv

ELEMENT = MM - 18.9984
EXAMPLES = [
    "trace",
    "charge_3",
    "combined_3",
    "shared",
    "cloudM",
    "combined",
    "combined_3_cn",
    "wall_3_cn",
    "wallM_3_cn",
    "wallM",
]
NAMES = ["L", "NL", "KN"]


def samples():
    with open(HERE / "inputs/liquid.csv") as f:
        r = list(csv.DictReader(f))
    out = {}
    for deg in sorted({int(a["C"]) for a in r}):
        z = {
            a["element"]: [float(a[k]) for k in ("mass_pct", "half_bar")]
            for a in r
            if int(a["C"]) == deg
        }
        out[deg + 273.15] = np.array([z[i] for i in ("Li", "Na", "K", "Cs")]).T
    return out


def analyze(x):
    return 100 * x * ELEMENT / (x @ MM)


def tangent(m, x, t):
    base = m.crust("LNKC").model.m

    def mu(z):
        return base.build(z).partials(t)[0] + change(m, z, t)[1] + R * t * np.log(z)

    eps = 1e-5
    p = np.eye(4)[:3] - np.eye(4)[-1]
    deriv = np.array([(mu(x + eps * d) - mu(x - eps * d)) / (2 * eps) for d in p])
    h = deriv @ p.T
    w = np.linalg.inv(np.linalg.cholesky((p / x) @ p.T * R * t))
    return np.linalg.eigvalsh(w @ ((h + h.T) / 2) @ w.T).min()


def unpack(z):
    v = np.r_[np.clip(z[:3], -8.0, 8.0), 0]
    e = np.exp(v - v.max())
    return e / e.sum()


def solve(c, y, t, seed, idx):
    a = np.log(seed[:-1] / seed[-1])

    def eq(z, detail=False):
        x = unpack(z)
        d, s, _ = c.prepare(x)(t, True)
        A = s[list(idx)]
        if len(idx) == 3:
            if not detail:
                return d[list(idx)] / 1e4
            solid = np.linalg.solve((A - x)[:, :3].T, y[:3] - x[:3])
        else:
            solid = z[3:]
        gap = x - y + solid @ (A - x)
        if detail:
            return x, d, A, solid, gap
        return np.r_[d[list(idx)] / 1e4, gap[:3]]

    z = a if len(idx) == 3 else np.r_[a, np.zeros(len(idx))]
    fit = root(eq, z, tol=1.0e-10, options={"factor": 0.5})
    if abs(fit.fun).max() > 1.0e-8:
        return None
    x, d, A, solid, bal = eq(fit.x, True)
    if (
        abs(bal).max() > 1e-8
        or d.max() > 1.0e-4
        or solid.min() < -1.0e-8
        or solid.sum() > 1 + 1.0e-8
    ):
        return None
    return x, solid, abs(bal).max(), d.max()


def start(m, y):
    c = m.crust("LNKC")
    lab, e, status = at_tie(c, "light")
    assert status == "ok" and e["kind"] == "eutectic" and lab == NAMES + ["LC"]
    a = np.linalg.solve(e["solids"].T, y)
    r = a / e["amounts"]
    assert a.min() > 0 and r.argmin() == 3 and 0 < r.min() < 1
    jump = r.min()
    flow = jump * (e["latent"] @ e["amounts"]) / (y @ MM)
    return e, jump, flow


def trace(m, y, temperatures):
    c = m.crust("LNKC")
    assert c.phases[:3] == NAMES
    e, jump, flow = start(m, y)
    hot = highest(c.prepare(y), lo=550.0)[0]
    last = e["x"]
    fast = replace(m, fast=True).crust("LNKC")
    active = (0, 1, 2)
    out = {}
    for t in sorted(set(temperatures) | {e["t"] + 0.0001, hot - 0.0001}):
        if t <= e["t"]:
            continue
        if t >= hot:
            x = y
            idx = ()
            solid = np.zeros(0)
            bal = 0.0
            spill = c.prepare(x)(t).max()
            assert spill < 1e-4
        else:
            substates = [active] + [
                a
                for n in (2, 1, 3)
                for a in combinations(range(3), n)
                if a != active and len(a) <= len(active)
            ]
            for idx in substates:
                res = solve(fast, y, t, last, idx)
                if res is not None:
                    break
            else:
                raise ValueError((m.name, t))
            x, solid, bal, spill = res
            active = idx
            last = x
        liquid = 1 - solid.sum()
        mass = liquid * (x @ MM) / (y @ MM)
        assert abs(liquid * x[3] - y[3]) < 1e-8
        amount = np.zeros(3)
        amount[list(idx)] = solid
        F = np.stack([fusion(i, t, c.ref)[:2] for i in c.model.ids], axis=-1)
        mus, A, _, _ = plane(c, t)
        af = np.linalg.solve(A.T, y)
        assert af.min() > 0
        u, v = A[1, 0], A[2, 1]
        form = 0.5 * (F[1, 0] + F[1, -1]) - c.standard(t)[2, 1]
        hs = -F[1] @ y + af[1] * 18895 * u + af[2] * 24770 * v + af[3] * form
        q = c.model.build(x)
        g, h, cp = q.bulk(t)
        _, s, latent = c.prepare(x)(t, True)
        hmix = (
            liquid * h
            + 18895 * s[1, 0] * amount[1]
            + 24770 * s[2, 1] * amount[2]
            - F[1] @ (y - liquid * x)
        )
        partial = q.partials(t)
        check = partial[1] @ y - amount @ latent[:3]
        assert abs(hmix - check) < 0.002
        gl, hl = c.model.build(y).bulk(t)[:2]
        gs = (mus - F[0]) @ y
        gg = (partial[0] + R * t * np.log(x)) @ y
        assert gg <= min(gs, gl + R * t * (y @ np.log(y))) + 0.002
        k = tangent(m, x, t)
        out[t] = [
            "+".join(NAMES[j] for j in idx) or "liquid",
            liquid,
            mass,
            *amount,
            *x,
            (hmix - hs) / (y @ MM),
            (hl - hmix) / (y @ MM),
            k,
            bal,
            spill,
        ]
    first = out[e["t"] + 0.0001]
    assert abs(first[1] - jump) < 0.0001 and abs(first[10] - flow) < 0.01
    return e["t"], hot, jump, flow, out


def main():
    raw, obs, events, stats = [], [], [], []
    data = samples()
    times = np.array(list(data))
    with open(HERE.parent / "entropy_transfer/inputs/dixon.csv") as f:
        pairs = [
            (float(q["Cs"]), float(q["T"]))
            for q in csv.DictReader(f)
            if q["table"] == "S6" and q["event"] == "LiCsF2 MP" and q["mode"] == "heat"
        ]
    for tag in EXAMPLES:
        print(tag, flush=True)
        m = ALL[tag]
        for name, y, peak in [("INL", EXACT, 661.919887140986)] + [
            (str(z), feed(z), u) for z, u in pairs
        ]:
            temps = [peak, peak - 2.4, peak + 2.4]
            if name == "INL":
                temps += (
                    [651.75, 652.15, 658.15, 726.05]
                    + list(np.arange(655.0, 745.0, 4))
                    + list(times)
                )
            low, hot, jump, flow, res = trace(m, y, temps)
            for t, b in res.items():
                raw.append([tag, name, t, *b])
            row = res[peak]
            events.append(
                [
                    tag,
                    name,
                    peak,
                    low,
                    hot,
                    jump,
                    flow,
                    row[0],
                    row[2],
                    row[10],
                    res[peak + 2.4][10] - res[peak - 2.4][10],
                    min(w[12] for w in res.values()),
                ]
            )
            if name != "INL":
                continue
            for t, (meas, bar) in data.items():
                b = res[t]
                pred = analyze(np.array(b[6:10]))
                for i, elem in enumerate(["Li", "Na", "K", "Cs"]):
                    obs.append(
                        [
                            tag,
                            t,
                            elem,
                            meas[i],
                            bar[i],
                            pred[i],
                            pred[i] - meas[i],
                            (pred[i] - meas[i]) / bar[i],
                            b[2],
                            analyze(y)[3] / meas[3],
                        ]
                    )
            for el in ["Li", "Na", "K", "Cs", "all"]:
                o = [v for v in obs if v[0] == tag and (v[2] == el or el == "all")]
                stats.append(
                    [
                        tag,
                        el,
                        len(o),
                        *errors([v[6] for v in o]),
                        *errors([v[7] for v in o]),
                        sum(abs(v[7]) <= 1 for v in o),
                    ]
                )
        save(
            "path",
            "model batch T solids mole mass L NL KN Li Na K Cs early remaining curvature balance spill",
            raw,
        )
        save(
            "events",
            "model batch event low hot jump heat solids mass early interval min_curve",
            events,
        )
        save(
            "liquid",
            "model T element observed bar predicted error scaled mass inferred",
            obs,
        )
        save(
            "accuracy", "model element n rms peak scaled_rms scaled_peak inside", stats
        )


if __name__ == "__main__":
    main()
