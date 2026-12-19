"""Retrospective leave-group-out selection, no parameter estimation.

Selection uses training columns only. External swaps are a diagnostic pool.
No pre-existing rule or scale is claimed to be blind to the archive.
"""

import numpy as np
from context41 import IDS, DATA, OUT, save, read, scores
from provenance import ledger, panels
from environments import catalog
from surfaces import variants


def load():
    runs = {}
    for f in ["temperatures", "local_temperatures", "factor_temperatures"]:
        for r in read(OUT / (f + ".csv")):
            k = r["model"]
            if k[0].isdigit():
                k = "factor_" + k
            z = r["id"], k
            value = float(r["error_K"])
            if z in runs:
                assert abs(value - runs[z]) < 1e-6
            runs[z] = value
    return runs


def groups(axis):
    if axis == "halide":
        return {i: DATA[i].a for i in IDS}
    if axis == "arity":
        return {i: str(len(DATA[i].s)) for i in IDS}
    if axis == "system":
        return {i: DATA[i].s + "-" + DATA[i].a for i in IDS}
    if axis == "source":
        return {r["id"]: r["family_hint"] for r in ledger()}
    if axis == "provenance":

        def broad(q):
            k = q["family_hint"]
            if k.startswith("SP_ref"):
                return "SP compilation"
            if k.startswith("Dixon"):
                return "Dixon family"
            if k.startswith("legacy"):
                return "legacy"
            if k.startswith("Janz"):
                return "Janz compilation"
            return k

        return {r["id"]: broad(r) for r in ledger()}
    raise ValueError(axis)


def all_metrics(e, tag, panel, base):
    err = np.array([e[i] for i in e])
    ref = np.array([base[i] for i in e])
    baseline = scores(e, ref, "study38", panel)
    r = scores(e, err, tag, panel)
    return dict(
        **r,
        new_severe=int(((abs(err) > 40) & (abs(ref) <= 40)).sum()),
        lost_pass=int(((abs(err) >= 10) & (abs(ref) < 10)).sum()),
        gained_pass=int(((abs(err) < 10) & (abs(ref) >= 10)).sum()),
        delta_system=r["equal_system_rms_K"] - baseline["equal_system_rms_K"],
        delta_peak=r["peak_K"] - baseline["peak_K"],
        delta_all=r["all_pass"] - baseline["all_pass"],
    )


def choose(e, pool, train, gate):
    base = e["study38"]
    vals = [
        all_metrics({i: e[tag][i] for i in train}, tag, "train", base) for tag in pool
    ]
    if gate:
        vals = [
            v
            for v in vals
            if v["new_severe"] == 0
            and v["delta_all"] >= 0
            and v["delta_system"] <= 1e-7
            and v["delta_peak"] < -1e-7
        ]
    if not vals:
        return "study38"

    def order(v):
        return (
            round(v["peak_K"], 6),
            round(v["equal_system_rms_K"], 6),
            v["new_severe"],
            -v["all_pass"],
            round(v["rms_K"], 6),
            v["model"],
        )

    return min(vals, key=order)["model"]


def run():
    pairs = load()
    e = {
        tag: {i: pairs[str(i), tag] for i in IDS}
        for tag in sorted({k for _, k in pairs})
    }
    base = e["study38"]
    families = {
        "molecular": [tag for tag in catalog() if tag.startswith(("M", "T"))],
        "external": [tag for tag in variants() if tag.startswith("replace_")],
        "ablation": [tag for tag in variants() if tag.startswith(("drop_", "only_"))],
    }
    outputs = []
    selected = []
    cross = []
    qual = []
    worst = []
    for tag, err in e.items():
        for name, ids in panels(ledger()):
            if ids:
                qual.append(all_metrics({i: err[i] for i in ids}, tag, name, base))
        for i in IDS:
            if abs(err[i]) > 40 or np.isfinite(DATA[i].width):
                w = DATA[i].width
                worst.append(
                    dict(
                        model=tag,
                        id=i,
                        system=DATA[i].s + "-" + DATA[i].a,
                        error=err[i],
                        ref=base[i],
                        severe=int(abs(err[i]) > 40),
                        width=w,
                        outside=max(abs(err[i]) - w, 0.0) if np.isfinite(w) else "",
                    )
                )
    for axis in ["system", "provenance", "source", "halide", "arity"]:
        labels = groups(axis)
        names = sorted(set(labels.values()))
        for k, pool in families.items():
            for gate in [True, False]:
                agg = {}
                for name in names:
                    test = [i for i in IDS if labels[i] == name]
                    train = [i for i in IDS if labels[i] != name]
                    tag = choose(e, pool, train, gate)
                    pred = {i: e[tag][i] for i in test}
                    assert set(agg).isdisjoint(pred)
                    agg.update(pred)
                    selected.append(
                        dict(
                            axis=axis,
                            pool=k,
                            gate=int(gate),
                            fold=name,
                            **all_metrics(pred, tag, "test", base),
                        )
                    )
                    for i in test:
                        cross.append(
                            dict(
                                axis=axis,
                                pool=k,
                                gate=int(gate),
                                fold=name,
                                model=tag,
                                id=i,
                                error=pred[i],
                                baseline=base[i],
                            )
                        )
                assert set(agg) == set(IDS)
                outputs.append(
                    dict(
                        axis=axis,
                        pool=k,
                        gate=int(gate),
                        folds=len(names),
                        changed=sum(abs(agg[i] - base[i]) > 1.0e-6 for i in IDS),
                        **all_metrics(agg, "selection", "all", base),
                    )
                )
    for name, rows in [
        ("qualified", qual),
        ("severe_widths", worst),
        ("grouped", outputs),
        ("folds", selected),
        ("cross", cross),
    ]:
        save(OUT / (name + ".csv"), rows)
    for r in outputs:
        if r["axis"] in ("system", "provenance"):
            print(
                r["axis"],
                r["pool"],
                r["gate"],
                r["changed"],
                *[
                    round(r[k], 2)
                    for k in [
                        "rms_K",
                        "equal_system_rms_K",
                        "peak_K",
                        "all_pass",
                        "new_severe",
                    ]
                ],
            )


if __name__ == "__main__":
    run()
