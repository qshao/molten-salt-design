"""Withheld assessment of the corrected shell models."""

from context42 import OUT, save, read, IDS, DATA, ORDER
import physical_screen
import shapes, phases
from grouped import groups, choose, all_metrics
from conserved42 import catalog42


def select42():
    e = {k: {} for k in ["study38", *catalog42()]}
    for q in read(OUT / "balance_temperatures.csv"):
        if q["id"].isdigit() and q["model"] in e:
            e[q["model"]][int(q["id"])] = float(q["error_K"])
    for k in e:
        assert set(e[k]) == set(IDS)
    assert max(abs(e["P12_free_rep"][i] - e["study38"][i]) for i in IDS) < 1e-7
    base = e["study38"]
    folds = []
    allscores = []
    for axis in ("system", "arity", "halide", "source", "provenance", "cation"):
        if axis == "cation":
            tests = {k: [i for i in IDS if k in DATA[i].s] for k in ORDER}
        else:
            labels = groups(axis)
            tests = {
                k: [i for i in IDS if labels[i] == k]
                for k in sorted(set(labels.values()))
            }
        for cat in ["all", "balanced"]:
            pool = [
                k
                for k, m in catalog42().items()
                if k != "P12_free_rep" and (cat == "all" or m.balanced)
            ]
            for gate in [True, False]:
                tab = {}
                changed = 0
                for k, idx in tests.items():
                    train = [i for i in IDS if i not in idx]
                    tag = choose(e, pool, train, gate)
                    if tag != "study38":
                        changed += 1
                    test = {i: e[tag][i] for i in idx}
                    tab.update(test)
                    folds.append(
                        dict(
                            axis=axis,
                            kind=cat,
                            gate=int(gate),
                            fold=k,
                            **all_metrics(test, tag, "test", base),
                        )
                    )
                if axis != "cation":
                    assert set(tab) == set(IDS)
                    allscores.append(
                        dict(
                            axis=axis,
                            kind=cat,
                            gate=int(gate),
                            tested=len(tests),
                            changed=changed,
                            **all_metrics(tab, "selected", "test", base),
                        )
                    )
    save(OUT / "balance_folds.csv", folds)
    save(OUT / "balance_groups.csv", allscores)


if __name__ == "__main__":
    physical_screen.OUT = phases.OUT = shapes.OUT = OUT
    tests = {**physical_screen.controls(), **catalog42()}
    physical_screen.summarize(tests, "balance_")
    select42()
    phases.invariants(tests, "balance_")
    phases.bounds(tests, "balance_")
    shapes.run(tests, "balance_")
