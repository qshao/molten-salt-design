"""Fixed train/hold protocol for a finite discrete family, with complete row identities."""

from base_model import c, np, OUT
from collections import Counter

ids = np.array(c.IDS)
keys = np.array([c.groups("system")[i] for i in ids])


def splits(axis):
    if axis == "cation":
        for k in c.ORDER:
            yield k, np.array([k in c.DATA[i].s for i in ids])
    else:
        m = c.groups(axis)
        for k in sorted(set(m.values())):
            yield k, np.array([m[i] == k for i in ids])


def rank(e, train, cost):
    a = np.abs(e[:, train])
    k = keys[train]
    eq = np.array([np.mean(a[:, k == s] ** 2, axis=1) for s in np.unique(k)])
    p = np.array([a[:, k == s].max(axis=1) for s in np.unique(k)])
    ok = p < 10
    lost = np.sum(ok[:, 0, None] & ~ok, axis=0)
    new_severe = ((a > 40) & (a[0] <= 40)).sum(axis=1)
    peak = p.max(0)
    tail = np.sort(p, axis=0)[-4:].mean(0)
    system = np.sqrt(eq.mean(0))
    point = np.sqrt((a * a).mean(1))
    guard = (
        (peak < peak[0] - 1e-7)
        & (system <= system[0] + 1e-7)
        & (lost == 0)
        & (new_severe == 0)
    )
    order = np.lexsort(
        (
            np.arange(len(e)),
            cost,
            point.round(7),
            system.round(7),
            tail.round(7),
            peak.round(7),
        )
    )
    keep = order[guard[order]]
    return {
        "guarded": keep[0] if len(keep) else 0,
        "raw": order[0],
        "forced": order[order != 0][0],
    }


def stats(e, k, base, part):
    r = c.all_metrics(e, k, part, base)
    peaks = {}
    for i in e:
        q = c.DATA[i]
        key = q.s + "-" + q.a
        peaks[key] = max(abs(e[i]), peaks.get(key, 0.0))
    r["worst4"] = np.mean(sorted(peaks.values())[-4:])
    outside = [
        max(0.0, abs(e[i]) - c.DATA[i].width) for i in e if np.isfinite(c.DATA[i].width)
    ]
    r["rms_outside"] = np.sqrt(np.mean(np.array(outside) ** 2)) if outside else ""
    return r


def run(out, cost, prefix="", exclude=()):
    raw = c.errors(out)
    name = ["study38"] + sorted(
        k for k, v in cost.items() if v <= 10 and k in raw and k not in exclude
    )
    assert len(name) > 1
    e = np.array([[raw[k][i] for i in ids] for k in name])
    cc = np.array([cost.get(k, 0) for k in name])
    base = raw["study38"]
    folds = []
    agg = []
    rows = []
    for axis in ["system", "source", "provenance", "halide", "cation"]:
        dic = {}
        counts = {}
        for key, test in splits(axis):
            assert np.any(test)
            for how, idx in rank(e, ~test, cc).items():
                k = name[idx]
                sub = {i: val for i, val in zip(ids[test], e[idx, test])}
                folds.append(
                    dict(
                        axis=axis, group=key, method=how, **stats(sub, k, base, "held")
                    )
                )
                dic.setdefault(how, {}).update(sub)
                counts.setdefault(how, Counter())[k] += 1
                rows.extend(
                    dict(axis=axis, group=key, method=how, model=k, id=i, error_K=v)
                    for i, v in sub.items()
                )
        if axis != "cation":
            for how, data in dic.items():
                assert set(data) == set(base)
                agg.append(
                    dict(
                        axis=axis,
                        method=how,
                        choices=str(dict(counts[how])),
                        **stats(data, "selector", base, "held"),
                    )
                )
    c.save(out / (prefix + "folds.csv"), folds)
    c.save(out / (prefix + "held_rows.csv"), rows)
    c.save(out / (prefix + "held.csv"), agg)
    c.save(
        out / (prefix + "scores_extra.csv"),
        [stats(d, k, base, "all") for k, d in raw.items()],
    )
    print(
        [
            (a["axis"], a["method"], round(a["rms_K"], 2), round(a["peak_K"], 2))
            for a in agg
            if a["method"] != "raw"
        ]
    )


if __name__ == "__main__":
    from bridge_model import library

    run(OUT / "bridge", library()[1])
