"""Independent balance, stability and descriptor sensitivity checks."""

from itertools import combinations
import numpy as np
from ladder35 import (
    PHASES,
    CODE,
    PURE,
    ANIONS,
    R,
    read,
    save,
    features,
    salts,
    composition,
    crossing,
    state,
    fusion,
)
from motifs35 import cell, sites
from search35 import metrics
from tree35 import label

HARD = ("cluster", ("field", "screen", "relax"))
SOFT = ("cluster", "smooth")


def stability():
    rows = []
    for a in ANIONS:
        for m in range(1, 5):
            for ids in combinations(CODE, m):
                s = "".join(ids)
                cp = np.array([float(PURE[k]["Cp1300"]) for k in salts(s, a)])
                # Include equimolar, enriched and observed compositions.
                xs = [np.full(m, 1.0 / m)]
                if m > 1:
                    xs.extend(np.eye(m) * 0.8 + 0.2 / m)
                    xs.extend(
                        composition(q)
                        for q in PHASES
                        if (q["system"], q["anion"]) == (s, a)
                    )
                for n in (2, 3):
                    for rule in [HARD, SOFT]:
                        counts = sites(n, m)[1]
                        D = np.eye(m)[:, :-1] - np.eye(m)[:, [-1]]
                        minima = []
                        caps = []
                        excess = []
                        bal = []
                        dh = []
                        roots = []
                        closed = []
                        for x in xs:

                            def at(t):
                                return cell(s, a, x, t, rule, n)

                            drive = []
                            for t in np.arange(450.0, 1501.0, 25.0):
                                mu, g, h, p, c = at(t)
                                closed.append(c)
                                bal.append(max(abs(p @ counts / n - x)))
                                if m > 1:
                                    mat = (counts.T * p) @ counts
                                    minima.append(
                                        np.linalg.eigvalsh(
                                            n * R * t * D.T @ np.linalg.solve(mat, D)
                                        )[0]
                                    )
                                du = 0.05
                                _, gp, hp, *_ = at(t + du)
                                _, gm, hm, *_ = at(t - du)
                                dh.append(abs(g - t * (gp - gm) / (2 * du) - h))
                                excess.append((hp - hm) / (2 * du))
                                caps.append(cp @ x + excess[-1])
                                drive.append(np.max(fusion(s, a, t) + mu))
                            roots.append(np.count_nonzero(np.diff(np.signbit(drive))))
                        rows.append(
                            [
                                s,
                                a,
                                n,
                                label(rule),
                                len(xs),
                                len(caps),
                                min(minima, default=None),
                                min(caps),
                                min(excess),
                                max(excess),
                                max(bal),
                                max(dh),
                                min(roots),
                                max(roots),
                                min(closed),
                                max(closed),
                            ]
                        )
    save(
        "stability",
        "system anion units rule compositions samples min_eigen min_Cp_proxy min_CpE max_CpE max_balance max_H_check min_cross max_cross min_closed max_closed",
        rows,
    )


def curves():
    rows = []
    points = []
    for a in ANIONS:
        inputs = read("fluoride_heat" if a == "F" else "drop", "inputs")
        for n in (2, 3):
            for rule in [HARD, SOFT, ("cluster", "relax")]:
                for t in [1121.0, 1176.0, 1360.0] if a == "F" else [1070.5]:
                    for x in np.linspace(0, 1, 101):
                        s, y = (
                            ("K", [1.0])
                            if x == 0
                            else ("L", [1.0])
                            if x == 1
                            else ("LK", [x, 1 - x])
                        )
                        _, g, h, p, c = cell(s, a, y, t, rule, n)
                        rows.append([a, n, label(rule), x, t, g, h, c])
                for q in inputs:
                    x = float(q["xLi"])
                    if a == "Cl":
                        x /= x + float(q["xK"])
                    t, h, w = map(float, [q["T"], q["H"], q["width"]])
                    y = cell("LK", a, [x, 1 - x], t, rule, n)[2]
                    points.append(
                        [
                            a,
                            n,
                            label(rule),
                            x,
                            t,
                            y,
                            h,
                            w,
                            y - h,
                            max(0.0, abs(y - h) - w) if np.isfinite(w) else None,
                        ]
                    )
    save("curves", "anion units rule xLi T GE HE closed", rows)
    save(
        "tree_calorimetry",
        "anion units rule xLi T predicted observed width error outside",
        points,
    )


def sensitivity():
    # Route only. Hold the energy scales at their baseline for isolating branch switches.
    rows = []
    scores = []
    for scale, pol in [(1.0, 1.0), (0.98, 1.0), (1.02, 1.0), (1.0, 0.9), (1.0, 1.1)]:
        for mode in ["hard", "smooth"]:
            e = []
            leaf = []
            heats = []
            for q in PHASES[:12]:
                a, s = q["anion"], q["system"]
                _, p, b = features(s, a)
                ratio = b[0, 1] * scale**3 / (2 * p[0, 1] * pol)
                gate = "screen" if ratio > 1 else "relax"
                rule = (
                    ("cluster", gate)
                    if mode == "hard"
                    else ("cluster", ("smooth", scale**3 / pol))
                )
                y = crossing(s, a, composition(q), rule)[0] - float(q["T_K"])
                e.append(y)
                leaf.append(gate if mode == "hard" else "blend")
                rows.append([a, s, mode, scale, pol, ratio, leaf[-1], y])
                if s == "LK":
                    errs = []
                    for r in read("fluoride_heat" if a == "F" else "drop", "inputs"):
                        x = float(r["xLi"])
                        if a == "Cl":
                            x /= x + float(r["xK"])
                        errs.append(
                            state(s, a, [x, 1 - x], float(r["T"]), rule)[2]
                            - float(r["H"])
                        )
                    heats.extend(metrics(np.array(errs)))
            scores.append(
                [mode, scale, pol, leaf.count("screen"), *metrics(np.array(e)), *heats]
            )
    save(
        "sensitivity",
        "anion system mode distance polarizability ratio leaf error",
        rows,
    )
    save(
        "gate_scores",
        "mode distance polarizability screened rms peak F_rms F_peak Cl_rms Cl_peak",
        scores,
    )


def intervals():
    rows = []
    scores = []
    for n in [2, 3]:
        for rule in [("ideal", "none"), HARD, SOFT]:
            errors = []
            scaled = []
            for q in read("cp", "inputs"):
                s = {"2": "LK", "4": "LC"}[q["partner"]]
                cp = np.array([float(PURE[k]["Cp1300"]) for k in salts(s, "F")])
                x, lo, hi, y, w = map(
                    float, [q[k] for k in ("xLi", "Tlo", "Thi", "Cp", "scale")]
                )
                v = np.array([x, 1 - x])
                dh = cell(s, "F", v, hi, rule, n)[2] - cell(s, "F", v, lo, rule, n)[2]
                prediction = v @ cp + dh / (hi - lo)
                errors.append(prediction - y)
                scaled.append((prediction - y) / w)
                rows.append(
                    [
                        n,
                        label(rule),
                        s,
                        x,
                        lo,
                        hi,
                        prediction,
                        y,
                        w,
                        prediction - y,
                        scaled[-1],
                    ]
                )
            scores.append(
                [
                    n,
                    label(rule),
                    len(errors),
                    *metrics(np.array(errors)),
                    *metrics(np.array(scaled)),
                    sum(abs(u) <= 1 for u in scaled),
                ]
            )
    save(
        "intervals",
        "units rule system xLi Tlo Thi predicted observed width error scaled",
        rows,
    )
    save("cp_scores", "units rule N rms peak scaled_rms scaled_peak inside", scores)


def hierarchy():
    from motifs35 import root

    table = []
    for q in read("hierarchy"):
        s, a = q["system"], q["anion"]
        ref = next((p for p in PHASES if p["system"] == s and p["anion"] == a), None)
        x = composition(ref) if ref else np.full(len(s), 1 / len(s))
        row = [
            a,
            s,
            q["salts"],
            len(s),
            q["source"],
            *([x[s.index(c)] if c in s else 0 for c in CODE]),
            q["observed"],
        ]
        for n in (2, 3):
            t = root(s, a, x, HARD, n)[0] if len(s) > 1 else None
            err = t - float(q["observed"]) if ref else None
            _, g, h, p, c = cell(s, a, x, 1300.0, HARD, n)
            pairs = sites(n, len(s))[1]
            unlike = 1 - p @ np.sum(pairs * (pairs - 1), axis=1) / (n * (n - 1))
            row.extend([t, err, g, h, c, unlike])
        table.append(row)
    save(
        "systems",
        "anion system salts count source xLi xNa xK xCs observed T2 error2 GE2 HE2 closed2 unlike2 T3 error3 GE3 HE3 closed3 unlike3",
        table,
    )


def phase_checks():
    from motifs35 import root

    rows = []
    for q in PHASES:
        if not q["width"]:
            continue
        for n in [2, 3]:
            w = float(q["width"])
            y = float(q["T_K"])
            t = root(q["system"], q["anion"], composition(q), HARD, n)[0]
            rows.append(
                [
                    q["system"],
                    q["anion"],
                    q["source"],
                    n,
                    y,
                    w,
                    t,
                    t - y,
                    (t - y) / w,
                    max(0, abs(t - y) - w),
                ]
            )
    save(
        "phase_widths",
        "system anion locator units T width predicted error scaled outside",
        rows,
    )
    scores = []
    for source in ["primary", "alternate"]:
        data = [
            next(
                p
                for p in (PHASES if source == "primary" else PHASES[::-1])
                if (p["system"], p["anion"]) == (q["system"], q["anion"])
            )
            for q in PHASES[:12]
        ]
        for z, cp in [(6, False), (4, False), (8, False), (6, True)]:
            for rule in [HARD, SOFT]:
                errs = np.array(
                    [
                        crossing(q["system"], q["anion"], composition(q), rule, z, cp)[
                            0
                        ]
                        - float(q["T_K"])
                        for q in data
                    ]
                )
                scores.append([source, z, int(cp), label(rule), *metrics(errs)])
    save("fixed_checks", "source z deltaCp rule rms peak", scores)


if __name__ == "__main__":
    phase_checks()
    hierarchy()
    intervals()
    sensitivity()
    curves()
    stability()
