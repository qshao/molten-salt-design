"""Estimate held series from small geometry- or uncertainty-selected input sets."""

from unknown import splits, rows, thresholds, envelope
from local import SIMPLE, listing, contact, tm, np, pd, Pool, OUT
from itertools import product
from collections import defaultdict


def trial(job):
    j, source, k, L, tol, rule = job
    r = contact(j)
    rest = [v for v in listing(j) if v.source == source]
    inputs = []
    data = []
    while rest:
        X = [0.0, 1.0] + [v.x for v in inputs]
        T = [tm(r, 0), tm(r, 1)] + [v.t for v in inputs]
        order = np.argsort(X)

        def gap(v):
            return (round(min(abs(x - v.x) for x in X), 12), -v.x)

        def base(v):
            return np.interp(v.x, np.array(X)[order], np.array(T)[order])

        def parts():
            for s in splits(inputs, tol):
                c = rows(r, s, k, tol)
                _, lo, status = thresholds(c)
                if np.isfinite(lo) and lo > L + 1.0e-6:
                    continue
                yield c

        seq = list(parts()) if len(inputs) >= 2 else []
        span = {}
        records = []
        for v in rest:
            row = dict(
                j=j,
                system=r.key,
                source=source,
                k=k,
                L=L,
                tol=tol,
                rule=rule,
                train=" ".join(i.id for i in inputs),
                n=len(inputs),
                target=v.id,
                x=v.x,
                t=v.t,
                linear=base(v),
                choices=len(seq),
            )
            if not seq:
                row.update(status="start" if len(inputs) < 2 else "conflict")
            else:
                choices = [envelope(r, v.x, k, L, c) for c in seq]
                if any(p["status"] != "ok" for p in choices):
                    row.update(status="unresolved")
                else:
                    a = min(p["low"] for p in choices)
                    b = max(p["high"] for p in choices)
                    assert b - a > -0.0001
                    span[v.id] = b - a
                    row.update(
                        status="bounded",
                        low=a,
                        high=b,
                        span=b - a,
                        error=(a + b) / 2 - v.t,
                        covered=a - tol <= v.t <= b + tol,
                        radius=(b - a) / 2 + tol,
                    )
            records.append(row)
        if rule == "uncertainty" and len(inputs) >= 3 and len(span) == len(rest):
            nxt = max(rest, key=lambda v: (span[v.id], gap(v)))
        else:
            nxt = max(rest, key=gap)
        for v in records:
            v["next"] = nxt.id
        data.extend(records)
        inputs.append(nxt)
        rest = [v for v in rest if v.x != nxt.x]
    return data


def run():
    jobs = []
    for j in SIMPLE:
        for src in sorted(set(w.source for w in listing(j))):
            for k in ["mol", "sp", "cal"]:
                if j == 4 and k == "cal":
                    continue
                for L, tol in [(17.0, 2.0), (24.0, 2.0), (24.0, 5.0)]:
                    jobs.append((j, src, k, L, tol, "geometry"))
                    if src == "Basin":
                        jobs.append((j, src, k, L, tol, "uncertainty"))
    with Pool(4) as p:
        d = pd.DataFrame([w for v in p.map(trial, jobs) for w in v])
    d.to_csv(OUT / "sparse.csv", index=False)
    score = []
    headers = ["j", "system", "source", "k", "L", "tol", "rule", "n", "train", "next"]
    for key, g in d.groupby(headers):
        ok = g[g.status == "bounded"]
        err = ok.error
        e = g.linear - g.t
        score.append(
            dict(
                **dict(zip(headers, key)),
                remaining=len(g),
                bounded=len(ok),
                strict=sum(abs(err) < 10.0),
                within=sum(abs(err) <= key[5]),
                rms=np.sqrt((err**2).mean()),
                worst=abs(err).max(),
                count=sum(ok.radius < 10),
                peak_radius=ok.radius.max(),
                overlap=ok.covered.sum(),
                linear_rms=np.sqrt((e**2).mean()),
                linear_worst=abs(e).max(),
                linear_pass=(abs(e) < 10).sum(),
            )
        )
    A = pd.DataFrame(score)
    A.to_csv(OUT / "sparse_scores.csv", index=False)
    print(d.status.value_counts())
    print(
        A.query("source=='Basin' & L==17 & k=='cal' & n>=2")
        .drop(columns=["j", "system", "source", "L", "k", "tol", "train"])
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
