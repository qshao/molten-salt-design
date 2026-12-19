"""Independent consistency checks, sensitivity analysis and transfer tests."""

import csv
import numpy as np
from scipy.optimize import brentq
from study37 import LAWS, BASE, OUT, rms, upper, TAGS, save, section, limits
from exchange import add, DATA, evaluate, stability, solve_targets, R, correction
from events36 import tie
from rubidium36 import drives
from study37 import invariants, sections
from itertools import combinations


def read(key):
    with (OUT / (key + ".csv")).open() as f:
        return list(csv.DictReader(f))


def diagnostics():
    # Keep the two source protocols separate and preserve the primary comparison.
    records = []
    for name, law in LAWS.items():
        for i in [12, 768, 19, 520]:
            q = DATA[i]
            t, k = upper(law, q.s, q.a, np.array(q.x))
            records.append(
                dict(
                    law=name,
                    case=q.source,
                    calc=t,
                    first=k,
                    low=q.t,
                    high=q.t,
                    error=t - q.t,
                )
            )
            if i == 19:
                records.append(
                    dict(
                        law=name,
                        case="S6_cooling",
                        calc=t,
                        first=k,
                        low=725.5,
                        high=725.5,
                        error=t - 725.5,
                    )
                )
        x = np.r_[np.array(DATA[12].x) * 0.95, 0.05]
        t, k = upper(law, "LNKC", "F", x)
        lo, hi = 443 + 273.15, 519 + 273.15
        records.append(
            dict(
                law=name,
                case="XRD_bracket",
                calc=t,
                first=k,
                low=lo,
                high=hi,
                error=max(lo - t, 0, t - hi),
            )
        )
    save("transfer", records)
    cases = []
    for parent in ["V12", "JV12"]:

        def make(strength):
            def law(s, a, x, t):
                return (
                    LAWS[parent](s, a, x, t)
                    + R * t * strength * correction(s, a, x, "local")[0]
                )

            return law

        def coefficient(strength):
            status, q = tie(TAGS[4], make(strength))
            assert status == "ok"
            return q[3][1]

        critical = brentq(coefficient, 0.5, 0.9)
        for v in [0, 0.5, np.log(2), 0.75, 0.9, 1, 1.1, 1.25, 1.5]:
            law = make(v)
            (se, qe), (sp, qp) = [tie(spec, law) for spec in TAGS[3:5]]
            assert se == sp == "ok"
            errs = []
            for i in [14, 768, 19]:
                q = DATA[i]
                errs.append(upper(law, q.s, q.a, np.array(q.x))[0] - q.t)
            cases.append(
                dict(
                    parent=parent,
                    scale=v,
                    critical=critical,
                    T1=qe[1],
                    type1=qe[4],
                    T2=qp[1],
                    type2=qp[4],
                    KC_lever=qp[3][1],
                    fixed14=errs[0],
                    INL=errs[1],
                    S6=errs[2],
                )
            )
    save("sensitivity", cases)


def derivative_checks():
    # Differentiate n*f(x) with independent amounts. Check d²f at fixed sum.
    rng = np.random.default_rng(37)
    for s, a in [("LKC", "F"), ("LNKC", "F"), ("LNKR", "Cl"), ("LNKRC", "F")]:
        for scope in ["local", "all"]:
            for _ in range(8):
                x = rng.dirichlet(np.full(len(s), 2.0))
                mu, f, H = correction(s, a, x, scope)
                assert abs(x @ mu - f) < 1.0e-11

                def G(v):
                    return v.sum() * correction(s, a, v / v.sum(), scope)[1]

                h = 1.0e-5
                m = np.array(
                    [(G(x + h * e) - G(x - h * e)) / (2 * h) for e in np.eye(len(x))]
                )
                assert np.max(abs(mu - m)) < 1.0e-8
                d = rng.normal(size=len(s))
                d -= d.mean()
                d /= np.linalg.norm(d)
                num = (G(x + d * h) - 2 * f + G(x - d * h)) / h**2
                assert abs(num - d @ H @ d) < 1.0e-5
                idx = np.arange(len(s))[::-1]
                q = correction(s[::-1], a, x[idx], scope)
                assert max(abs(mu[idx] - q[0])) < 1.0e-12
    for i, j in combinations("LNKRC", 2):
        for a in ["F", "Cl"]:
            assert correction(i + j, a, np.array([0.4, 0.6]), "all")[1] == 0
    assert limits([[0, -0.1, 0.1, 1, 0.9, 1.1], [1, 0.9, 1.1, 2, 1.9, 2.1]])[0] > 0


def graph_checks():
    graph = []
    for row in read("points"):
        p, s, name = row["panel"], row["s"], row["law"]
        if name not in ("JV12", "local", "Vlocal", "global_rule", "SP"):
            continue
        law = LAWS[name]
        u, v, w = [float(row[k]) for k in ("xlo", "x", "xhi")]
        T, lo, hi = [float(row[k]) for k in ("T", "lo", "hi")]

        def calc(z):
            return upper(
                law, s, "F", section(p, z / 100, "S5" if s == "LNC" else "printed")
            )[0]

        t = [calc(u), float(row["calc"]), calc(w)]
        gap = min(max(0, z - hi, lo - z) for z in t)
        graph.append(
            dict(
                law=name,
                panel=p,
                x=v,
                T=T,
                lower_x=t[0],
                nominal=t[1],
                upper_x=t[2],
                gap=gap,
            )
        )
    save("reading", graph)
    out = []
    for name in ["JV12", "local", "Vlocal", "global_rule", "SP"]:
        for p in ("8a", "8b", "both8", "all"):
            v = [
                r
                for r in graph
                if r["law"] == name
                and (
                    p == "all"
                    or r["panel"] == p
                    or (p == "both8" and r["panel"].startswith("8"))
                )
            ]
            e = np.array([r["gap"] for r in v])
            out.append(
                dict(
                    law=name,
                    panel=p,
                    n=len(v),
                    rms=rms(e),
                    peak=max(e),
                    passes=sum(e < 10),
                )
            )
    save("reading_scores", out)


def audited_roots():
    out = []
    for name in ("JV12", "local", "Vlocal", "global_rule", "reverse"):
        for q in (z for z in read("ledger") if z["law"] == name and len(z["s"]) >= 3):
            law = LAWS[name]
            sample = DATA[int(q["id"])]
            x = np.array(sample.x)
            s, a = sample.s, sample.a
            t = float(q["pred"])

            def drive(u):
                return max(drives(s, a, law(s, a, x, u), u).values())

            assert abs(drive(t)) < 1e-5
            slope = (drive(t - 0.01) - drive(t + 0.01)) / 0.02
            grid = np.linspace(450.0, 1500.0, 43)
            v = np.array([drive(u) > 0 for u in grid])
            crosses = np.count_nonzero(v[1:] != v[:-1])
            out.append(
                dict(
                    law=name,
                    id=q["id"],
                    s=s,
                    a=a,
                    normal_slope=slope,
                    crossings=crosses,
                )
            )
            assert crosses == 1 and v[0] and slope > 0
    save("roots", out)


def smooth_turns():
    # Search for additional extrema within each fixed solid branch.
    rows = []
    for name in ("JV12", "local", "Vlocal", "global_rule"):
        for p in [r["panel"] for r in read("sections") if r["law"] == name]:
            sample = [r for r in read("curves") if r["law"] == name and r["panel"] == p]
            for left_point, m, r in zip(sample, sample[1:], sample[2:]):
                if len({q["solid"] for q in (left_point, m, r)}) != 1:
                    continue
                a, b, c = [float(q["T"]) for q in (left_point, m, r)]
                if (b - a) * (c - b) < 0:
                    rows.append(
                        dict(
                            law=name,
                            panel=p,
                            x=m["x"],
                            T=b,
                            phase=m["solid"],
                            kind="minimum" if a > b else "maximum",
                            step=float(r["x"]) - float(m["x"]),
                        )
                    )
    assert rows
    save("smooth_turns", rows)


def verify():
    st = read("scores")
    for row in csv.DictReader((BASE / "results/grades_groups.csv").open()):
        if row["group"] == "core" and row["law"] in LAWS:
            got = next(r for r in st if r["law"] == row["law"] and r["group"] == "all")
            for k in ("rms", "peak", "passes"):
                assert abs(float(row[k]) - float(got[k])) < 1.0e-6
    by_index = {(r["law"], r["id"]): float(r["pred"]) for r in read("ledger")}
    for r in read("ledger"):
        for parent, child in [("V12", "Vlocal"), ("JV12", "local")]:
            if r["law"] == parent and (r["a"] != "F" or not set("LKC") <= set(r["s"])):
                assert abs(by_index[parent, r["id"]] - by_index[child, r["id"]]) < 1e-7
    for name in ["JV12", "V12", "local", "Vlocal"]:
        match = [
            r
            for r in read("invariants")
            if r["law"] == name and r["source"] == "D7_55b"
        ]
        assert len(match) == 1
        assert match[0]["kind"] == (
            "peritectic" if name in ["local", "Vlocal"] else "eutectic"
        )
    for r in read("invariants"):
        assert r["status"] == "ok"
    for r in read("stability"):
        assert float(r["min_curvature"]) > 0
    assert len(read("ledger")) == len(LAWS) * 391
    assert len(read("points")) == len(LAWS) * 70
    assert len(read("differences")) == len(LAWS) * (62 + 54)
    for r in read("overview"):
        assert int(r["slope_clear"]) == 45 and int(r["bend_clear"]) == 3
    print(
        "Reproduced all five reference scores and verified counts, roots, levers, derivatives and sampled stability."
    )


if __name__ == "__main__":
    add()
    derivative_checks()
    solve_targets()
    evaluate()
    invariants()
    stability()
    diagnostics()
    sections()
    graph_checks()
    audited_roots()
    smooth_turns()
    verify()
