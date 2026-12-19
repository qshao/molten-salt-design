"""Separate high-temperature bounds, solidus hypotheses and independent arrest data."""

import csv
from scipy.optimize import brentq
import numpy as np
from equilibrium import (
    DATA,
    IDS,
    BIG,
    MODEL,
    states,
    drives,
    highT,
    onset,
    solidus,
    fmt,
    save,
    HERE,
    OPS,
    base_H,
    tangent,
    correction,
    R,
)
from multi36 import pixels


def score(name, values):
    v = np.abs(np.asarray(values))
    return dict(
        name=name,
        n=len(v),
        rms=np.sqrt(np.mean(v**2)),
        peak=max(v),
        passed=int(sum(v < 10)),
    )


def ledger():
    with (HERE.parent / "exchange38/results/predictions.csv").open() as f:
        ref = {
            int(r["id"]): float(r["pred"])
            for r in csv.DictReader(f)
            if r["name"] == "bridge"
        }
    rows = []
    for i in IDS:
        q = DATA[i]
        b = np.array(q.x)

        def drive(t):
            mu = MODEL(q.s, q.a, b, t)
            d = drives(q.s, q.a, mu, t)
            return max((d[k], k) for k in q.s)

        t = brentq(lambda t: drive(t)[0], 400, 1550)
        u = ref[i]
        assert t <= u + 0.0001
        diff = t - q.t
        x = MODEL(q.s, q.a, b, u)
        d0 = drives(q.s, q.a, x, u)
        d1 = states(q.s, q.a, x, u)
        assert d0.keys() == d1.keys() and max(abs(d0[k] - d1[k][0]) for k in d0) < 1e-5
        rows.append(
            dict(
                id=i,
                s=q.s,
                a=q.a,
                source=q.source,
                x=fmt(b),
                obs=q.t,
                width=q.width,
                liquidus=u,
                error=u - q.t,
                floor=t,
                pure=drive(t)[1],
                raw_floor=max(0.0, diff),
                over10=int(diff >= 10),
                width_floor=max(0.0, diff - q.width) if np.isfinite(q.width) else "",
            )
        )
    save("floor", rows)
    return rows


def diagnostics():
    rows = []
    for i in BIG:
        if 675 <= i <= 767:
            continue
        q = DATA[i]
        b = np.array(q.x)
        t, x, p, tol = onset(i)
        u, tag = highT(q.s, q.a, b)
        assert t <= u + 0.0001
        H = base_H(q.s, q.a, x, t, "V12") + correction(q.s, q.a, x, OPS)[2]
        D = tangent(x)
        eig = 1 + np.linalg.eigvalsh(D.T @ H @ D)[0]
        assert eig > 0
        m = np.array([y for k, w, y in p])
        levers = np.linalg.lstsq(m.T, x, rcond=None)[0]
        off = max(abs(levers @ m - x))
        rows.append(
            dict(
                id=i,
                s=q.s,
                a=q.a,
                source=q.source,
                obs=q.t,
                width=q.width,
                feed=fmt(b),
                liquidus=u,
                err_hi=u - q.t,
                first=tag,
                solidus=t,
                err_lo=t - q.t,
                range_K=u - t,
                incipient=fmt(x),
                max_shift_pp=max(abs(x - b)) * 100,
                solids=" ".join(k for k, w, y in p),
                amounts=fmt([w for k, w, y in p]),
                compositions=" ".join(fmt(y) for k, w, y in p),
                span_residual=off,
                levers=fmt(levers) if off < 1e-6 else "",
                curvature=eig,
                support_gap=tol,
            )
        )
    save("events", rows)
    return rows


def lower():
    rows = []

    def add(k, s, x, t, lo, hi):
        v, y, p, _ = solidus(s, "F", np.array(x))
        rows.append(
            dict(
                source=k,
                s=s,
                feed=fmt(x),
                T=t,
                low=lo,
                high=hi,
                pred=v,
                error=v - t,
                solids=" ".join(k for k, w, y in p),
            )
        )

    for panel, s, case, event, z, left, right, t, lo, hi, *xs in pixels():
        if event == "lower":
            add(panel, s, xs[:3], t, lo, hi)
    add("Dixon S5", "LNC", DATA[13].x, 730.2, "", "")
    add("INL zero rate", "LNKC", DATA[768].x, 378.6 + 273.15, "", "")
    save("lower", rows)
    return rows


def solid_sensitivity():
    rows = []
    for w in [-5000, -2500, 0, 2500, 5000, 7500, 10000]:
        err = []
        for i in IDS:
            q = DATA[i]
            if q.s == "KR" and q.a == "F":
                u, lab = highT(q.s, q.a, np.array(q.x), w)
                err.append(u - q.t)
        result = score("KR", err)
        for i in [523, 524]:
            q = DATA[i]
            u, lab = highT(q.s, q.a, np.array(q.x), w)
            t, x, p, g = onset(i, w)
            assert w < 2 * R * t
            rows.append(
                dict(
                    W=w,
                    id=i,
                    liquidus=u,
                    solidus=t,
                    err_hi=u - q.t,
                    err_lo=t - q.t,
                    **result,
                )
            )
    save("sensitivity", rows)


def run():
    table = ledger()
    events = diagnostics()
    low = lower()
    solid_sensitivity()
    summary = []
    for label, ids in [
        ("all", IDS),
        ("larger", BIG),
        ("binary", [i for i in IDS if i not in BIG]),
    ]:
        for tag in ["error", "raw_floor"]:
            summary.append(
                score(label + "_" + tag, [r[tag] for r in table if r["id"] in ids])
            )
    for label, ids in [("ORNL", [522, 523, 524]), ("table", [r["id"] for r in events])]:
        for tag in ["err_hi", "err_lo"]:
            summary.append(
                score(label + "_" + tag, [r[tag] for r in events if r["id"] in ids])
            )
    summary.append(
        score(
            "Dixon_Fig10_lower",
            [r["error"] for r in low if r["source"] in ["10a", "10b"]],
        )
    )
    save("scores", summary)


if __name__ == "__main__":
    run()
