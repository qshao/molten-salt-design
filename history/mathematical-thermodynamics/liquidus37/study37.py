"""Fixed-model phase and curve diagnostics for Study 36. Run with python study37.py."""

import csv
import sys
from pathlib import Path
from itertools import product
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "overlap36"
sys.path.insert(0, str(BASE))
from combine36 import Combo  # noqa: E402
from coexist36 import muSP  # noqa: E402
from events36 import TAGS, tie, locate  # noqa: E402
from multi36 import pixels, section  # noqa: E402
from arrests36 import upper  # noqa: E402
from rubidium36 import drives  # noqa: E402

LAWS = dict(
    SP=muSP,
    C1=Combo("", "C1"),
    V12=Combo("", "V12"),
    JV1=Combo("J", "V1"),
    JV12=Combo("J", "V12"),
)
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)


def save(key, rows):
    with (OUT / (key + ".csv")).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def rms(v):
    return np.sqrt(np.mean(np.square(v)))


def sign(low, high):
    return int(low > 0) - int(high < 0)


def deriv(x, y):
    # K / mol% and K / (mol%)^2
    slopes = np.diff(y) / np.diff(x)
    return slopes[0] if len(x) == 2 else 2 * (slopes[1] - slopes[0]) / (x[2] - x[0])


def limits(rows):
    # Slopes attain extremes at corners. For curvature only the sign is used.
    # Its numerator is multi-affine; positive spacings preserve sign.
    assert all(left_point[2] < r[1] for left_point, r in zip(rows, rows[1:]))
    bounds = [list(product(r[1:3], r[4:6])) for r in rows]
    vals = [deriv(*np.array(v).T) for v in product(*bounds)]
    return min(vals), max(vals)


def assess(x, y, pred, phase):
    # At the observed center coordinates, compare finite differences of the same order.
    return dict(
        measured=deriv(x, y),
        predicted=deriv(x, pred),
        same_end_phases=int(len(set(phase)) == 1),
    )


def sections():
    panels = {}
    for p, s, c, e, z, zlo, zhi, t, tlo, thi, *_ in pixels():
        if e == "upper" and c == ("S5" if p.startswith("6") else "printed"):
            panels.setdefault((p, s, c), []).append(
                [100 * z, 100 * zlo, 100 * zhi, t, tlo, thi]
            )
    assert sum(map(len, panels.values())) == 70
    summaries, details, turns, curves, points = [], [], [], [], []
    refs = {
        (r["law"], r["source"], round(float(r["T"]), 5)): float(r["nominal"])
        for r in csv.DictReader((BASE / "results/readout_points.csv").open())
        if r["group"] == "sections"
    }
    for (p, s, c), data in panels.items():
        d = np.array(sorted(data))
        x, _, _, y, _, _ = d.T
        for name, law in LAWS.items():

            def solve(u):
                return upper(law, s, "F", section(p, u / 100, c))

            coords = [solve(u) for u in x]
            pred = np.array([v[0] for v in coords])
            phases = [v[1] for v in coords]
            for r, t, k in zip(d, pred, phases):
                if name in ("SP", "C1", "V12", "JV1", "JV12"):
                    assert abs(t - refs[name, p, round(r[3], 5)]) < 1e-6
                points.append(
                    dict(
                        law=name,
                        panel=p,
                        s=s,
                        x=r[0],
                        xlo=r[1],
                        xhi=r[2],
                        T=r[3],
                        lo=r[4],
                        hi=r[5],
                        calc=t,
                        solid=k,
                        error=t - r[3],
                    )
                )
            e = pred - y
            sums = dict(
                law=name,
                panel=p,
                s=s,
                n=len(d),
                rms=rms(e),
                worst=max(abs(e)),
                passes=sum(abs(e) < 10),
                bias=e.mean(),
                centered_rms=rms(e - e.mean()),
            )
            for k, label in [(2, "slope"), (3, "bend")]:
                clear = match = 0
                for j in range(len(x) - k + 1):
                    sl = slice(j, j + k)
                    lo, hi = limits(d[sl])
                    a = assess(x[sl], y[sl], pred[sl], phases[sl])
                    direction = sign(lo, hi)
                    agree = (
                        int(np.sign(a["predicted"]) == direction) if direction else ""
                    )
                    if direction:
                        clear += 1
                        match += agree
                    details.append(
                        dict(
                            law=name,
                            panel=p,
                            kind=label,
                            start=x[j],
                            end=x[j + k - 1],
                            **a,
                            low=lo if k == 2 else "",
                            high=hi if k == 2 else "",
                            resolved_sign=direction,
                            agree=agree,
                            phases=" ".join(phases[sl]),
                        )
                    )
                sums[label + "_clear"] = clear
                sums[label + "_matched"] = match
            grid = np.linspace(x[0], x[-1], 241)
            path = [solve(z) for z in grid]
            for z, (t, h) in zip(grid, path):
                curves.append(dict(law=name, panel=p, x=z, T=t, solid=h))
            edges = []
            for left_point, r, left, right in zip(grid, grid[1:], path, path[1:]):
                if left[1] == right[1]:
                    continue

                def balance(z):
                    zz = section(p, z / 100, c)
                    t, _ = solve(z)
                    vals = drives(s, "F", law(s, "F", zz, t), t)
                    return vals[left[1]] - vals[right[1]]

                u = brentq(balance, left_point, r)
                assert abs(balance(u)) < 1.0e-5
                t, _ = solve(u)
                h = min(0.001, (u - grid[0]) / 2, (grid[-1] - u) / 2)
                dl = (t - solve(u - h)[0]) / h
                dr = (solve(u + h)[0] - t) / h
                edges.append((u, t))
                turns.append(
                    dict(
                        law=name,
                        panel=p,
                        x=u,
                        T=t,
                        left=left[1],
                        right=right[1],
                        slope_left=dl,
                        slope_right=dr,
                        minimum=int(dl < 0 < dr),
                    )
                )
            lowest = min(
                [(z, t) for z, (t, _) in zip(grid, path)] + edges, key=lambda r: r[1]
            )
            j = np.argmin(y)
            sums.update(
                switches=len(edges),
                observed_low_x=x[j],
                observed_low_T=y[j],
                curve_low_x=lowest[0],
                curve_low_T=lowest[1],
                low_inside=int(0 < j < len(y) - 1),
            )
            summaries.append(sums)
    for key, rows in zip(
        ["sections", "differences", "switches", "curves", "points"],
        [summaries, details, turns, curves, points],
    ):
        save(key, rows)
    group = []
    for name in LAWS:
        w = [q for q in summaries if q["law"] == name]
        e = [r["error"] for r in points if r["law"] == name]
        group.append(
            dict(
                law=name,
                n=len(e),
                rms=rms(e),
                peak=max(np.abs(e)),
                passes=sum(np.abs(e) < 10),
                centered_rms=np.sqrt(
                    sum(q["n"] * q["centered_rms"] ** 2 for q in w) / len(e)
                ),
                **{
                    k: sum(q[k] for q in w)
                    for k in (
                        "slope_matched",
                        "slope_clear",
                        "bend_matched",
                        "bend_clear",
                    )
                },
            )
        )
    save("overview", group)
    return panels


def fmt(x):
    return "/".join(f"{v:.9f}" for v in x)


def invariants():
    rows = []
    for name, law in LAWS.items():
        for spec in TAGS:
            a, s, branch, st, src = spec
            if not src:
                continue
            x, t, event = locate(src)
            status, q = tie(spec, law)
            assert q is not None
            v, T, Y, lever, kind, extra, other = q
            assert max(abs(lever @ Y - v)) < 1e-8
            vals = drives(s, a, law(s, a, v, T), T)
            assert max(abs(vals[tag]) for tag in st.split()) < 1.0e-4
            if status == "ok":
                assert max(vals.values()) < 1e-4
            fixed, first = upper(law, s, a, x)
            rows.append(
                dict(
                    law=name,
                    s=s,
                    a=a,
                    source=src,
                    phases=st,
                    status=status,
                    event=event,
                    kind=kind,
                    reference=t,
                    calc=T,
                    tie_error=T - t,
                    upper=fixed,
                    first=first,
                    upper_error=fixed - t,
                    shift=fixed - T,
                    observed_x=fmt(x),
                    predicted_x=fmt(v),
                    dx_mol_percent=max(abs(x - v)) * 100,
                    levers=fmt(lever),
                    reported_feed_levers=fmt(np.linalg.solve(Y.T, x)),
                    other=other,
                    extra_drive=extra,
                )
            )
    save("invariants", rows)
    # Compare the same predicted contact with all three alternative reports.
    alt = []
    for r in rows:
        if r["s"] != "NKC":
            continue
        for ref in csv.DictReader((BASE / "inputs/ternary.csv").open()):
            if ref["sys"] != "NKC":
                continue
            x = np.array([float(ref[c]) for c in "abc"])
            T = float(ref["T"])
            fixed, first = upper(LAWS[r["law"]], "NKC", "F", x)
            alt.append(
                dict(
                    law=r["law"],
                    ref=ref["source"],
                    T=T,
                    fixed_error=fixed - T,
                    first=first,
                    tie_error=r["calc"] - T,
                    dx_mol_percent=100
                    * max(abs(x - np.fromstring(r["predicted_x"], sep="/"))),
                )
            )
    save("nkc_alternatives", alt)
