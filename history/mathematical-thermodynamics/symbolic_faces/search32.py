"""Blocked selection over a library of fixed mechanistic Gibbs functions."""

import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def save(file, fields, rows):
    with (HERE / "results" / (file + ".csv")).open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields.split())
        w.writerows(rows)


def scores(x):
    return [np.sqrt(np.mean(x**2)), np.max(abs(x))]


def choose(err, ids):
    # Equal emphasis on relative RMS and maximum error, with a worst-metric guard.
    m = err[:, ids]
    s = np.array([scores(v) for v in m])
    q = s / s[0]
    return min(range(len(s)), key=lambda j: (q[j].max(), q[j].mean(), j))


SYS = ["LNC", "LKC", "NKC"]


def search():
    src = HERE.parent / "melting_events" / "results"
    rows = read(src / "panels.csv")
    # Use all non-wall cases with archived pressure and hot-point passes.
    pool = [
        v["model"]
        for v in read(src / "screen.csv")
        if v["pass_PH"] == "1" and not v["model"].startswith("wall")
    ]
    assert pool[0] == "trace"
    keys = [
        v
        for v in read(HERE.parent / "statistical_network/results/panels.csv")
        if v["name"] == "fixed"
    ]
    report = []
    held = []
    picked = []
    detail = []
    for cut in ["S5", "printed"]:
        keep = [i for i, v in enumerate(keys) if v["sys"] != "LNC" or v["cut"] == cut]
        labels = np.array([keys[i]["panel"] for i in keep])
        sys = np.array([keys[i]["sys"] for i in keep])

        def get(k):
            a = [r for r in rows if r["name"] == k]
            assert len(a) == len(keys)
            for q, r in zip(keys, a, strict=True):
                assert r["sys"] == q["sys"] and r["cut"] == q["cut"]
                np.testing.assert_allclose(
                    [float(q[i]) for i in ["a", "b", "c", "T"]],
                    [float(r[i]) for i in ["a", "b", "c", "obs"]],
                    atol=1e-8,
                )
            return [float(a[i]["residual"]) for i in keep]

        err = np.array([get(k) for k in pool])
        assert err.shape[1] == 70
        single = np.zeros(70)
        local = np.zeros(70)
        final = np.zeros(70)
        for panel in np.unique(labels):
            test = labels == panel
            s = sys[test][0]
            i = choose(err, ~test)
            j = choose(err, (sys == s) & ~test)
            single[test] = err[i, test]
            local[test] = err[j, test]
            held.append(
                [
                    cut,
                    s,
                    panel,
                    test.sum(),
                    pool[i],
                    pool[j],
                    *scores(err[0, test]),
                    *scores(single[test]),
                    *scores(local[test]),
                ]
            )
        for s in SYS:
            ids = sys == s
            j = choose(err, ids)
            picked.append(
                [
                    cut,
                    s,
                    pool[j],
                    *scores(err[0, ids]),
                    *scores(err[j, ids]),
                    *scores(local[ids]),
                ]
            )
            final[ids] = err[j, ids]
        for method, y in [
            ("trace", err[0]),
            ("single_blocked", single),
            ("faces_blocked", local),
            ("faces_full", final),
            ("pointwise_oracle", abs(err).min(0)),
        ]:
            report.append([cut, len(pool), method, *scores(y), sum(abs(y) > 50)])
            for s in SYS:
                mask = sys == s
                detail.append([cut, method, s, mask.sum(), *scores(y[mask])])
    save("comparison", "cut nodes method rms max over50", report)
    save(
        "folds",
        "cut system panel n global_choice local_choice trace_rms trace_max global_rms global_max local_rms local_max",
        held,
    )
    save(
        "selected",
        "cut system law trace_rms trace_max full_rms full_max blocked_rms blocked_max",
        picked,
    )
    save("systems", "cut method system n rms max", detail)


if __name__ == "__main__":
    search()
