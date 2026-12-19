"""Retrospective leave-source-out sensitivity on the fixed 100-entry experiment.
Keeps both binary and ternary readings of Lu in a single block.
"""

from context42 import OUT, read, save, DATA, IDS, PREV, scores
from basin42 import metrics


def assemble():
    def digest(y, k):
        return read(OUT / (y + "_" + k + ".csv"))

    raw = {}
    for prefix, tag, extra in [
        ("net", 0, "net"),
        ("shared", None, "shared"),
        ("tri", None, "tri"),
        ("directed", None, "directed"),
        ("soft", 24700, "soft"),
    ]:

        def key(q):
            return (q["model"], tag if tag is not None else int(q["W"]))

        def valid(q):
            return prefix != "net" or q["sol"] == "base"

        for q in digest(prefix, "hist" if prefix == "soft" else "history"):
            if not valid(q):
                continue
            i = int(q["id"])
            r = raw.setdefault(key(q), {})
            r[str(i)] = (q["s"], float(q["e"]), "H" + str(DATA[i].source))
        for q in digest(prefix, "tests" if prefix == "soft" else "events"):
            if not valid(q) or not q["id"].startswith("Lu"):
                continue
            for k in ["onset", "upper"]:
                if q["e_" + k]:
                    raw[key(q)][q["id"] + "_" + k] = (q["s"], float(q["e_" + k]), "Lu")
    basin = read(OUT / "basin_temperatures.csv")
    test = {}
    for n, w in list(raw):
        z = raw[n, w]
        a = [q for q in basin if int(q["W"]) == w and q["model"] == n and q["te"]]
        if not a and n in ["38", "SP", "Lu", "swapLK"] + list(
            __import__("network42").NET
        ):
            continue
        if not a:
            if n not in [
                "smallH",
                "smallS",
                "largeH",
                "largeS",
                "none",
                "linearH",
                "linearS",
                "closedH",
                "closedS",
                "freeS",
                "freeH",
            ]:
                continue
            a = [
                q for q in basin if int(q["W"]) == w and q["model"] == "38" and q["te"]
            ]
        for q in a:
            z["B" + q["id"]] = ("LK", float(q["e"]), "Basin")
        assert len(z) == 100
        test[n, w] = z
    return test


def score(data, ids):
    return metrics([(i, data[i][0], data[i][1]) for i in ids])


def main():
    test = assemble()
    ref = ("38", 0)
    lead = ("smallS", 100000)
    ids = list(test[ref])
    base = test[ref]
    assert all(z.keys() == base.keys() for z in test.values())
    table = []
    comp = []
    for i in ids:
        s, e, g = base[i]
        comp.append(
            dict(
                id=i,
                system=s,
                source=g,
                base=e,
                common=test["38", 100000][i][1],
                smallS=test[lead][i][1],
                smallH=test["smallH", 100000][i][1],
                SP=test["SP", 0][i][1],
            )
        )
    save(OUT / "hundred.csv", comp)
    for (n, w), z in test.items():
        a = score(z, ids)
        r = next(
            q
            for p in ["basin", "directed", "soft", "tri"]
            for q in read(OUT / (p + "_scores.csv"))
            if (q["model"], int(q["W"])) == (n, w) and q["panel"] == "all"
        )
        assert abs(a["rms"] - float(r["rms"])) < 1e-7
        table.append(dict(name=n, W=w, **a))
    save(OUT / "hundred_scores.csv", table)
    # Limit the reranking to the inherited binary parents and late local
    # equations. External reduced networks remain comparators only.
    pool = [
        k
        for k in test
        if k[0]
        in [
            "38",
            "none",
            "smallS",
            "smallH",
            "largeS",
            "largeH",
            "linearS",
            "linearH",
            "freeS",
            "freeH",
            "closedH",
            "closedS",
        ]
    ]
    out = []
    summ = []
    for level in ["source", "panel", "chemistry"]:

        def group(i):
            if level == "source":
                return base[i][2]
            if level == "panel":
                return "history" if i.isdigit() else base[i][2]
            return base[i][0]

        labels = sorted(set(map(group, ids)))
        selected = {}
        for g in labels:
            train = [i for i in ids if group(i) != g]
            hold = [i for i in ids if group(i) == g]
            q = {k: score(test[k], train) for k in pool}

            def rank(k):
                return (
                    round(q[k]["peak"], 5),
                    round(q[k]["equal"], 5),
                    k != ref,
                    k[0] != "38",
                    k[1],
                    k[0],
                )

            winner = min(pool, key=rank)
            for i in hold:
                selected[i] = test[winner][i]
            for kind, k in [
                ("base", ref),
                ("fixed", lead),
                ("common", ("38", 100000)),
                ("chosen", winner),
            ]:
                out.append(
                    dict(
                        level=level,
                        group=g,
                        kind=kind,
                        name=k[0],
                        W=k[1],
                        training_peak=q[k]["peak"],
                        training_equal=q[k]["equal"],
                        **score(test[k], hold),
                    )
                )
        for kind, z in [
            ("base", base),
            ("common", test["38", 100000]),
            ("fixed", test[lead]),
            ("chosen", selected),
        ]:
            r = dict(level=level, kind=kind, **score(z, ids))
            summ.append(r)
            if kind == "chosen":
                print(
                    level,
                    round(r["rms"], 3),
                    round(r["equal"], 3),
                    round(r["peak"], 3),
                    r["pass10"],
                    r["allpass"],
                )
    save(OUT / "held.csv", out)
    save(OUT / "held_scores.csv", summ)
    hist = {
        int(q["id"]): float(q["error_K"])
        for q in read(PREV / "factor_temperatures.csv")
        if q["model"] == "study38" and q["id"].isdigit()
    }
    assert len(hist) == 391
    tab = []
    for (n, w), z in test.items():
        # Arithmetic sensitivity only. Inconsistent faces outside the local system.
        e = [z[str(i)][1] if str(i) in z else hist[i] for i in IDS]
        tab.append(dict(W=w, **scores(IDS, e, n, "arithmetic_only")))
    save(OUT / "bookkeeping.csv", tab)
    print(len(test), len(pool), len(ids))


if __name__ == "__main__":
    main()
