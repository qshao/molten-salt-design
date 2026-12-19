"""Selection on training rows. No global re-ranking on the test rows."""

from lab import np, read, save, DATA, IDS, HERE, ORDER
from grouped import groups, all_metrics
from collections import Counter


def errors(out):
    e = {}
    for r in read(out / "temperatures.csv"):
        if r["id"].isdigit():
            e.setdefault(r["model"], {})[int(r["id"])] = float(r["error_K"])
    return e


labels = np.array([DATA[i].s + "-" + DATA[i].a for i in IDS])


def rank(err, idx, cost):
    a = abs(err[:, idx])
    base = a[0]
    sy = labels[idx]
    sq = a * a
    blocks = [sq[:, sy == s] for s in sorted(set(sy))]
    eq = np.sqrt(np.mean([v.mean(1) for v in blocks], axis=0))
    passed = np.array([v.max(1) < 100 for v in blocks])
    peak = a.max(1)
    severe = ((a > 40) & (base <= 40)).sum(1)
    lost = (passed[:, 0, None] & ~passed).sum(0)
    ok = (peak < peak[0] - 1e-7) & (eq <= eq[0] + 1e-7) & (lost == 0) & (severe == 0)
    order = np.lexsort(
        (
            np.arange(len(cost)),
            cost,
            np.round(sq.mean(1), 6),
            -passed.sum(0),
            severe,
            np.round(eq, 6),
            np.round(peak, 6),
        )
    )
    valid = order[ok[order]]
    return dict(raw=order[0], guarded=valid[0] if len(valid) else 0)


def cv(e, out, complexity=None):
    names = ["study38"] + sorted(k for k in e if k not in ("SP", "stackS", "study38"))
    cost = np.array([(complexity or {}).get(k, 0) for k in names])
    err = np.array([[e[k][i] for i in IDS] for k in names])
    rows = []
    summary = []
    for axis in ["system", "source", "provenance", "halide", "cation"]:
        if axis == "cation":
            folds = {k: np.array([k in DATA[i].s for i in IDS]) for k in ORDER}
        else:
            mapping = groups(axis)
            folds = {
                k: np.array([mapping[i] == k for i in IDS])
                for k in sorted(set(mapping.values()))
            }
        pooled = {"raw": {}, "guarded": {}}
        freq = {r: Counter() for r in pooled}
        for key, test in folds.items():
            for method, n in rank(err, ~test, cost).items():
                tag = names[n]
                freq[method][tag] += 1
                held = {i: e[tag][i] for i, t in zip(IDS, test) if t}
                rows.append(
                    dict(
                        axis=axis,
                        group=key,
                        method=method,
                        **all_metrics(held, tag, "held", e["study38"]),
                    )
                )
                pooled[method].update(held)
        if axis != "cation":
            for method, es in pooled.items():
                assert set(es) == set(IDS)
                summary.append(
                    dict(
                        axis=axis,
                        method=method,
                        selected=str(dict(freq[method])),
                        **all_metrics(es, "selector", "held", e["study38"]),
                    )
                )
    save(out / "folds.csv", rows)
    save(out / "held.csv", summary)


if __name__ == "__main__":
    out = HERE / "results"
    cv(errors(out), out)
