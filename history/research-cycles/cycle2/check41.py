"""Independent score aggregation and completeness checks, with no refitting."""

from collections import defaultdict
from math import isclose, sqrt, isfinite
from statistics import fmean

from context41 import IDS, DATA, read, OUT


def rows(name):
    return read(OUT / (name + ".csv"))


def same(a, b):
    assert isclose(float(a), float(b), abs_tol=1.0e-8, rel_tol=1.0e-11), (a, b)


def check(tab, key):
    assert set(tab) == set(IDS)
    groups = defaultdict(list)
    dif = []
    for i, e in tab.items():
        q = DATA[i]
        groups[q.s, q.a].append(abs(e))
        if isfinite(q.width):
            dif.append(abs(e) - q.width)
    for col, v in dict(
        n=len(tab),
        systems=len(groups),
        rms_K=sqrt(fmean(e * e for e in tab.values())),
        equal_system_rms_K=sqrt(
            fmean(fmean(e * e for e in g) for g in groups.values())
        ),
        peak_K=max(map(abs, tab.values())),
        above40=sum(abs(e) > 40 for e in tab.values()),
        below10=sum(abs(e) < 10 for e in tab.values()),
        all_pass=sum(max(g) < 10 for g in groups.values()),
        widths=len(dif),
        inside=sum(e <= 0 for e in dif),
        max_outside_K=max([0.0] + dif),
    ).items():
        same(key[col], v)


def run():
    assert len(rows("derivatives")) == 780
    assert (
        max(abs(float(v)) for q in rows("closure") for k, v in q.items() if k != "id")
        < 3.0e-11
    )
    assert all(int(q["n"]) == 52 for q in rows("local_checks"))
    for prefix, n in [("", 32), ("local_", 28)]:
        tab = defaultdict(dict)
        for r in rows(prefix + "temperatures"):
            e = float(r["predicted_K"]) - float(r["T_K"])
            same(e, r["error_K"])
            if r["id"].isdigit():
                i = int(r["id"])
                same(DATA[i].t, r["T_K"])
                assert i not in tab[r["model"]]
                tab[r["model"]][i] = e
        actual = [r for r in rows(prefix + "scores") if r["panel"] == "full"]
        assert len(tab) == n == len(actual)
        for r in actual:
            check(tab[r["model"]], r)

    def group(r):
        return r["axis"], r["pool"], r["gate"]

    tests = defaultdict(dict)
    for r in rows("cross"):
        t = tests[group(r)]
        i = int(r["id"])
        assert i not in t
        t[i] = float(r["error"])
    assert len(tests) == len(rows("grouped")) == 30
    for r in rows("grouped"):
        check(tests[group(r)], r)
    cation = [
        r for r in rows("cation") if r["pool"] == "molecular" and r["gate"] == "1"
    ]
    assert len(cation) == 5 and all(r["model"] == "study38" for r in cation)
    by_model = defaultdict(dict)
    for r in rows("numerical_rows"):
        e = float(r["prediction"]) - float(r["observed"])
        same(e, r["error"])
        if r["outside"]:
            same(r["outside"], max(0, abs(e) - float(r["width"])))
        by_model[r["model"]][r["id"]] = e
    assert len(by_model) == 74 and all(len(t) == 29 for t in by_model.values())
    for r in rows("protocol_pairs"):
        t = by_model[r["model"]]
        a, b = t[r["heat"]], t[r["cool"]]
        same(a - b, r["cool_minus_heat"])
        same(max(abs(a), abs(b)), r["worst"])
        assert (float(r["worst"]) < 10) == bool(int(r["both_pass"]))
    assert len(rows("protocol_pairs")) == 9 * 74
    seq = {q["model"]: q for q in rows("sequence")}
    assert (
        seq["study38"]["right_sequence"] == "1" and seq["SP"]["right_sequence"] == "0"
    )
    proof = rows("shell_joint_verified")
    assert len(proof) == 136
    for n, h in ((24, 10000), (36, 0)):
        block = [
            q
            for q in proof
            if float(q["cap"]) == 6 and int(q["n"]) == n and float(q["H"]) == h
        ]
        assert len(block) == 4 and all(float(r["min_Jmol"]) > 0 for r in block)
    print(
        "Recomputed full and grouped scores, checked pairs, reactions and shell evidence."
    )


if __name__ == "__main__":
    run()
