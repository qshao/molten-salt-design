from core import (
    BIG,
    DATA,
    TRIPLES,
    SYS,
    features,
    predict,
    save,
    stats,
    key,
    PARENTS,
    OUT,
    read,
)

OPS = ["none", "b+", "b-", "b7", "b1", "b2", "b3", "b4", "b5"] + [
    j + k
    for j in ("q", "a", "c", "m")
    for k in ("21", "20", "10", "12", "02", "01")
    if j != "m" or k[0] > k[1]
]


def compute():
    save("features", [dict(s=s, a=a, **features(s, a)) for s, a in TRIPLES])
    rows = []
    summary = []
    for parent in PARENTS:
        for s, a in SYS:
            if len(s) != 3:
                continue
            ids = [i for i in BIG if key(i) == s + "-" + a]
            for op in OPS:
                err = {}
                for i in ids:
                    t, k = predict(i, parent, {(s, a): op})
                    err[i] = t - DATA[i].t
                    rows.append(
                        dict(
                            parent=parent,
                            s=s,
                            a=a,
                            op=op,
                            id=i,
                            pred=t,
                            first=k,
                            error=err[i],
                        )
                    )
                summary.append(dict(parent=parent, s=s, a=a, op=op, **stats(ids, err)))
    save("basis", summary)
    save("basis_points", rows)


def review():
    scores = read(OUT / "basis.csv")
    for s, a in SYS:
        if len(s) != 3:
            continue
        r = [v for v in scores if v["s"] == s and v["a"] == a and v["parent"] == "V12"]
        print(
            s,
            a,
            " ".join(
                v["op"]
                + ":"
                + str(round(float(v["rms"]), 1))
                + "/"
                + str(round(float(v["peak"])))
                + "/"
                + v["passes"]
                for v in [r[0]] + sorted(r, key=lambda z: float(z["rms"]))[:4]
            ),
        )


if __name__ == "__main__":
    compute()
    review()
