"""Omit NaF–CsF from all ranking, including the initial training partitions."""

from loops import IDS, DATA, ROOT, errors, np, save, ORDER
from folds import rank
from grouped import groups, all_metrics
from collections import Counter


def run(n):
    out = ROOT / f"cycle{n}" / "results"
    e = errors(out)
    eligible = lambda k: k.startswith("core") and not k.endswith("_half")
    for_pool = {"compact": eligible}
    if n == 11:
        for_pool["diagnostic"] = lambda k: k != "SP" and not k.startswith("NC_F")
    else:
        for_pool["diagnostic"] = lambda k: k.startswith("diag_") and k.endswith("dist")
    reserved = np.array([(DATA[i].s, DATA[i].a) == ("NC", "F") for i in IDS])
    assert sum(reserved) == 33
    rows = []
    detail = []
    for pool, keep in for_pool.items():
        names = ["study38"] + sorted(k for k in e if keep(k) and k != "study38")
        err = np.array([[e[k][i] for i in IDS] for k in names])
        for axis in ["system", "source", "provenance", "halide", "cation", "reserved"]:
            if axis == "reserved":
                folds = {"NC-F": reserved}
            elif axis == "cation":
                folds = {k: np.array([k in DATA[i].s for i in IDS]) for k in ORDER}
            else:
                g = groups(axis)
                folds = {
                    k: np.array([g[i] == k for i in IDS])
                    for k in sorted(set(g.values()))
                }
            counts = Counter()
            held = {}
            for key, test in folds.items():
                train = ~(test | reserved)
                k = names[rank(err, train, np.zeros(len(names)))["guarded"]]
                counts[k] += 1
                h = {i: e[k][i] for i, v in zip(IDS, test) if v}
                held.update(h)
                detail.append(
                    dict(
                        pool=pool,
                        axis=axis,
                        group=key,
                        ntrain=sum(train),
                        **all_metrics(h, k, "held", e["study38"]),
                    )
                )
            if axis != "cation":
                assert len(held) == (33 if axis == "reserved" else 391)
                rows.append(
                    dict(
                        pool=pool,
                        axis=axis,
                        choices=str(dict(counts)),
                        **all_metrics(held, "selector", "held", e["study38"]),
                    )
                )
    save(out / "reserved_folds.csv", detail)
    save(out / "reserved.csv", rows)


if __name__ == "__main__":
    for n in (11, 12):
        run(n)
