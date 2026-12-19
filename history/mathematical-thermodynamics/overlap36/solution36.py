"""Stress the CsF-rich branch and the NaF–CsF diagram with optional solid solubility."""

import numpy as np
from scipy.optimize import brentq
from ladder35 import R, save, read, composition, PHASES
from conflict36 import delta, row
from solids36 import costs, liquid, phase, solid_max, metrics, compound

KINDS = "table", "delta", "janaf"


def possible(kind, dx, d=1, n=32):
    """Bound either partial, allowing a different degree >= d at each event."""
    t1 = np.linspace(935.7, 940.7, n + 1)
    t2 = np.linspace(938.2, 943.2, n + 1)
    x = np.linspace(0.15 - dx, 0.15 + dx, 2 * n + 1)
    hmax = row(kind, dx, 0, 2.5, 3, 10000.0, 100.0)[14]
    change = np.maximum(
        abs(1 / t1[:-1, None] - 1 / t2[None, 1:]),
        abs(1 / t1[1:, None] - 1 / t2[None, :-1]),
    )
    excess = np.array([-delta(0, 0.65 - dx, t, kind) for t in t1[1:]])
    g0 = excess[:, None] / (4 * (0.35 + dx) ** 2) - change * hmax / R
    g = g0.min(axis=0)[:, None, None]
    assert g.min() > 0
    w, v = 1 - 2 * x[None, :-1, None], 1 - 2 * x[None, 1:, None]
    a = 1 / (2 * np.exp(2 * g * np.linspace(0, 1, n + 1) / d) - 1)
    r = np.sqrt(w * w + (1 - w * w) * a * a)
    f = (1 + a) / (1 + r)
    # Cover 1/degree in [0,1/d]. For larger degree the two factors
    # change in opposite directions, so enclose both independently.
    ratioL = np.full_like(f[:, :, 1:], np.inf)
    last = np.ones_like(a)
    for inv in np.linspace(0.0, 1.0 / d, 9)[1:]:
        lower = 1 / (2 * np.exp(2 * g * np.linspace(0, 1, n + 1) * inv) - 1)
        hi = np.sqrt(w * w + (1 - w * w) * lower * lower)
        lo = np.sqrt(v * v + (1 - v * v) * last * last)
        fac = (1 + lower) / (1 + hi)
        ratioL = np.minimum(ratioL, (1 + v) * (1 + v / lo[:, :, :-1]) * fac[:, :, 1:])
        last = lower
    ratioC = (1 - w) * (1 - w / r[:, :, 1:]) * f[:, :, 1:]
    cost = np.array([costs("LC", "F", t, kind)[0] / (R * t) for t in t2[:-1]])
    vL = np.exp(cost[:, 0, None] - g[:, :, 0] * ratioL.mean(axis=2)) * x[1:]
    vC = np.exp(cost[:, 1, None] - g[:, :, 0] * ratioC.mean(axis=2)) * (1 - x[:-1])
    assert np.maximum(vL, vC).max() < 1
    ceiling_L = R * t2[1:, None] * np.maximum(0, np.log(vL / (1 - vC)))
    ceiling_C = R * t2[1:, None] * np.maximum(0, np.log(vC / (1 - vL)))
    # Compound cannot precipitate here even at the ideal liquid envelope.
    line = (
        R * 938.2 * 0.5 * np.log(x[-1] * (1 - x[-1])) - compound("F", 938.2, "mixed")[1]
    )
    return [
        kind,
        dx,
        d,
        n,
        g.min(),
        vL.max(),
        vC.max(),
        1 - vC.max(),
        ceiling_L.max(),
        ceiling_C.max(),
        line,
    ]


def saturated(s, x, model, host=None, w=0.0, cap=1.0, kind="table"):
    def drive(t):
        mu = liquid(model, s, "F", x, t)
        v = phase(s, "F", t, mu, kind)
        if host is None:
            return v
        j = s.index(host)
        di = mu + costs(s, "F", t, kind)[0]
        val, y = solid_max(di[j], di[1 - j] - w, t, 0.0, 0.0, cap)
        return max(v, (val, host + "+" + s[1 - j], y))

    t = brentq(lambda u: drive(u)[0], 400.0, 1500.0)
    return t, *drive(t)[1:]


def thresholds():
    rows = []
    for kind in KINDS:
        for dx in (0.0, 0.003, 0.01):
            for d in (1, 2, 4, 1.0e10):
                for n in (8, 16, 32, 64):
                    rows.append(possible(kind, dx, d, n))
    save(
        "solution_bound",
        "standard dx d_min subdivisions min_strength max_L max_C min_L_dilution W_L_max W_C_max line_upper",
        rows,
    )


def stress():
    out = []
    per = []
    for s in ["LC", "NC"]:
        panel = [
            (q["group"], float(q["a"]), float(q["T"]))
            for q in read("fluoride_phase", "inputs")
            if q["sys"] == s
        ]
        q = next(q for q in PHASES if q["system"] == s and q["anion"] == "F")
        panel.append(("anchor", composition(q)[0], float(q["T_K"])))
        for model in ["ideal", "SP", "35"]:
            for host, w, cap in [(None, 0.0, 1.0)] + [
                (h, w, y)
                for h in s
                for w in [0.0, 10448.0, 18895.0, 24770.0]
                for y in [0.02, 0.085, 0.25, 1.0]
            ]:
                groups = {}
                for g, u, t in panel:
                    x = np.array([u, 1 - u])
                    calc, sol, y = saturated(s, x, model, host, w, cap)
                    part = liquid(model, s, "F", x, t) + costs(s, "F", t)[0]
                    full = R * t * np.logaddexp(*(part / (R * t)))
                    v = phase(s, "F", t, liquid(model, s, "F", x, t))
                    out.append(
                        [
                            s,
                            model,
                            host,
                            w,
                            cap,
                            g,
                            u,
                            t,
                            calc,
                            calc - t,
                            sol,
                            y,
                            *part,
                            full,
                            v[0],
                        ]
                    )
                    groups.setdefault(g, []).append(calc - t)
                    if g != "anchor":
                        groups.setdefault("all", []).append(calc - t)
                    if g == "thesis" and round(u, 2) in [0.15, 0.25, 0.65]:
                        groups.setdefault("resolved", []).append(calc - t)
                for g, errs in groups.items():
                    per.append(
                        [
                            s,
                            model,
                            host,
                            w,
                            cap,
                            g,
                            len(errs),
                            *metrics(errs),
                            max(errs),
                            min(errs),
                            sum(abs(e) <= 2.5 for e in errs)
                            if g in ("thesis", "resolved")
                            else None,
                        ]
                    )
    save(
        "solution_points",
        "system model host W cap group first T calc error solid y d_light d_Cs max_ideal_solid base_drive",
        out,
    )
    save(
        "solution_scores",
        "system model host W cap group n rms peak max min inside",
        per,
    )


def alternatives():
    out = []
    for q in read("fluoride_phase", "inputs"):
        u, t = float(q["a"]), float(q["T"])
        if q["sys"] != "LC":
            continue
        i = int(u < 0.5)
        for kind in KINDS:
            value = delta(i, max(u, 1 - u), t, kind)
            ideal = brentq(lambda y: delta(i, max(u, 1 - u), y, kind), 400, 1500)
            out.append(
                [
                    kind,
                    q["group"],
                    u,
                    t,
                    ideal,
                    t - ideal,
                    "LC"[i],
                    value,
                    value * R * t,
                ]
            )
    save("source_sign", "standard group xLi T ideal offset host mu_RT mu", out)


if __name__ == "__main__":
    thresholds()
    stress()
    alternatives()
