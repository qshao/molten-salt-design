from collections import Counter
import numpy as np
from core import (
    TRIPLES,
    PRIOR,
    BIG,
    DATA,
    IDS,
    REF,
    stats,
    save,
    read,
    law,
    features,
    predict,
    TAGS,
    tie,
    locate,
    section,
    drives,
    R,
    fmt,
)
from route import selected, bridge, routing
from study37 import limits, deriv


def evaluate():
    rows = []
    scores = []
    systems = []
    events = []
    hosts = []
    press = []
    ops_table = []
    pref = read(PRIOR.parent / "overlap36/results/pressure.csv")
    pure = next(r for r in pref if r["ref"] == "piecewise" and r["multiplier"] == "2")
    groups = {
        "all": IDS,
        "larger": BIG,
        "ternary": [i for i in BIG if len(DATA[i].s) == 3],
        "quaternary": [i for i in BIG if len(DATA[i].s) == 4],
        "tabulated": [i for i in BIG if not (675 <= i <= 767)],
        "sections": [i for i in BIG if 675 <= i <= 767],
    }
    for nm, (parent, ops) in selected().items():
        model = law(parent, ops)
        err = {}
        for (s, a), op in ops.items():
            ops_table.append(dict(name=nm, s=s, a=a, node=op))
        for i in IDS:
            q = DATA[i]
            t, k = predict(i, parent, ops)
            err[i] = t - q.t
            rows.append(
                dict(
                    name=nm,
                    id=i,
                    s=q.s,
                    a=q.a,
                    source=q.source,
                    x=fmt(q.x),
                    T=q.t,
                    width=q.width,
                    pred=t,
                    first=k,
                    error=err[i],
                )
            )
            if i not in BIG:
                orig = next(v for v in REF if v["law"] == parent and int(v["id"]) == i)
                assert abs(t - float(orig["pred"])) < 1.0e-5
            else:
                x = np.array(q.x)

                def drive(temp):
                    return max(
                        drives(q.s, q.a, model(q.s, q.a, x, temp), temp).values()
                    )

                assert abs(drive(t)) < 1.0e-5 and drive(t - 0.01) > 0 > drive(t + 0.01)
                grid = np.array([drive(z) > 0 for z in np.linspace(450, 1500, 22)])
                assert grid[0] and sum(grid[1:] != grid[:-1]) == 1
        for group, ids in groups.items():
            widths = [i for i in ids if np.isfinite(DATA[i].width)]
            scores.append(
                dict(
                    name=nm,
                    group=group,
                    **stats(ids, err),
                    widths=len(widths),
                    inside=sum(abs(err[i]) <= DATA[i].width for i in widths),
                )
            )
        for s, a in sorted({(DATA[i].s, DATA[i].a) for i in IDS}):
            ids = [i for i in IDS if (DATA[i].s, DATA[i].a) == (s, a)]
            systems.append(dict(name=nm, s=s, a=a, **stats(ids, err)))
        for sp in TAGS:
            a, s, _, st, src = sp
            if not src:
                continue
            x, t, kind = locate(src)
            status, v = tie(sp, model)
            assert status == "ok"
            y, tp, matrix, w, reaction, competitor, other = v
            assert max(abs(w @ matrix - y)) < 1.0e-6
            for ref in [src] if src != "D8_56" else [src, "D8_57", "D8_58"]:
                x, t, kind = locate(ref)
                events.append(
                    dict(
                        name=nm,
                        s=s,
                        a=a,
                        src=ref,
                        reported=kind,
                        predicted=reaction,
                        obs=t,
                        T=tp,
                        error=tp - t,
                        obs_x=fmt(x),
                        pred_x=fmt(y),
                        dx=max(abs(y - x)) * 100,
                        phases=st,
                        levers=fmt(w),
                        other_drive=competitor,
                    )
                )
        for z in [0, 0.01, 0.02, DATA[768].x[-1], 0.03, 0.04, 0.043, 0.05, 0.075, 0.1]:
            x = (
                np.r_[np.array(DATA[12].x) * (1 - z), z]
                if z > 0
                else np.array(DATA[12].x)
            )
            s = "LNKC" if z > 0 else "LNK"
            from study37 import upper

            t, k = upper(model, s, "F", x)
            hosts.append(dict(name=nm, x=z, T=t, first=k))
            if z == 0.043:
                a = np.exp(model(s, "F", x, 900)[-1] / (R * 900))
                pp = float(pure["P1"]) * a + 2 * float(pure["P2"]) * a * a
                press.append(
                    dict(
                        name=nm,
                        activity=a,
                        pressure=pp,
                        error=pp - 0.52,
                        widths=(pp - 0.52) / 0.018,
                    )
                )
    for key, table in [
        ("predictions", rows),
        ("scores", scores),
        ("systems", systems),
        ("invariants", events),
        ("host", hosts),
        ("vapor", press),
        ("choices", ops_table),
    ]:
        save(key, table)


def decisions():
    trials = read(PRIOR.parent / "overlap36/results/sensitivity_design.csv")
    counts = {k: Counter() for k in TRIPLES}
    for row in trials:
        if row["box"] != "joint":
            continue
        dr = tuple(float(row[n]) for n in list(row)[2:]) + (0.0,)

        def desc(s, a):
            return features(s, a, dr)

        out = bridge(routing("field", "m10", "b5", desc), desc)
        for k, node in out.items():
            counts[k][node] += 1
    save(
        "choice_sensitivity",
        [
            dict(s=k[0], a=k[1], nominal=selected()["bridge"][1][k], decision=op, n=n)
            for k, cnt in counts.items()
            for op, n in sorted(cnt.items())
        ],
    )


def shape():
    obs = read(PRIOR / "results/points.csv")
    output = []
    details = []
    samples = []
    turns = []
    from study37 import upper

    for nm in ["V12", "Study37", "bridge", "bridge4", "annealed"]:
        p, m = selected()[nm]
        model = law(p, m)
        for panel in ("6a", "6b", "8a", "8b", "10a", "10b", "10c", "10d"):
            subset = [v for v in obs if v["law"] == "JV12" and v["panel"] == panel]
            s = subset[0]["s"]
            w = np.array(
                [
                    [float(v[k]) for k in ("x", "xlo", "xhi", "T", "lo", "hi")]
                    for v in subset
                ]
            )

            def calc(z):
                return upper(
                    model,
                    s,
                    "F",
                    section(panel, z / 100, "S5" if s == "LNC" else "printed"),
                )

            t = []
            gaps = []
            for z, left_coord, h, y, lower, hi in w:
                v, k = calc(z)
                t.append(v)
                gaps.append(
                    min(
                        max(lower - u, u - hi, 0)
                        for u in [v, calc(left_coord)[0], calc(h)[0]]
                    )
                )
            for j in (2, 3):
                for i in range(len(w) - j + 1):
                    box = w[i : i + j]
                    lo, hi = limits(box)
                    sign = int(lo > 0) - int(hi < 0)
                    pred = deriv(box[:, 0], t[i : i + j])
                    details.append(
                        dict(
                            name=nm,
                            panel=panel,
                            order=j - 1,
                            x=box[0, 0],
                            end=box[-1, 0],
                            obs=deriv(box[:, 0], box[:, 3]),
                            pred=pred,
                            resolved=sign,
                            correct=int(np.sign(pred) == sign) if sign else "",
                        )
                    )
            err = t - w[:, 3]
            output.append(
                dict(
                    name=nm,
                    panel=panel,
                    n=len(w),
                    rms=np.mean(err**2) ** 0.5,
                    peak=max(abs(err)),
                    passes=sum(abs(err) < 10),
                    read_peak=max(gaps),
                    read_rms=np.mean(np.square(gaps)) ** 0.5,
                    read_passes=sum(np.array(gaps) < 10),
                )
            )
            sample = []
            for z in np.linspace(w[0, 0], w[-1, 0], 121):
                v, k = calc(z)
                sample.append(dict(name=nm, panel=panel, x=z, T=v, first=k))
            for a, b, c in zip(sample, sample[1:], sample[2:]):
                if (b["T"] - a["T"]) * (c["T"] - b["T"]) < 0:
                    turns.append(
                        dict(
                            **b,
                            change=int(a["first"] != c["first"]),
                            kind="min" if a["T"] > b["T"] else "max",
                        )
                    )
            samples.extend(sample)
    save("sections", output)
    save("differences", details)
    save("curves", samples)
    save("turns", turns)


if __name__ == "__main__":
    evaluate()
    decisions()
    shape()
