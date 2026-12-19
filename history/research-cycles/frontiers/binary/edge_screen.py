"""Primary comparisons of deterministic conditional forecasts."""

from edge_contact import (
    contact,
    CONTACT,
    FEEDS,
    BINARY,
    EUT,
    OUT,
    c,
    np,
    pd,
    R,
    drive,
    system,
    brentq,
)
from count_law import edge, library, usable
from hold import stats
from multiprocessing import Pool


def input_for(i):
    q = c.DATA[i]
    return CONTACT.get((q.s, q.a))


def point(r, n, law, x, T):
    z = edge(r, n, law, x, T)
    p = np.log([x, 1 - x]) + z.mu(x) / (R * T)
    value, key = drive(r.s, r.a, p, T)
    return value, key, 1 + x * (1 - x) * z.hess / (R * T), z


def predict(r, n, law, x, check=False):
    def active(t):
        return point(r, n, law, x, t)

    def f(t):
        return active(t)[0]

    if f(400.0) <= 0 or f(1550.0) >= 0:
        return dict(status="unbracketed")
    t = brentq(f, 400.0, 1550.0)
    v, k, gam, y = active(t)
    slope = (f(t + 0.01) - f(t - 0.01)) / 0.02
    count = ""
    if check:
        z = np.array([f(t0) for t0 in np.arange(400.0, 1551.0, 25.0)])
        count = sum((z[1:] <= 0) != (z[:-1] <= 0))
    return dict(
        status="computed",
        pred=t,
        phase=k,
        relative=gam,
        slope=slope,
        samples=count,
        gex=y.g,
        Hex=y.enthalpy,
        Cpex=y.cp,
    )


def run1(k):
    name, m = k
    rows = []
    for i in BINARY:
        if i in FEEDS or input_for(i) is None:
            continue
        r = contact(input_for(i))
        q = c.DATA[i]
        info = dict(
            model=name,
            id=i,
            system=r.key,
            kind=r.kind,
            contact_id=r.i,
            x=q.x[0],
            observed=q.t,
            source=q.source,
        )
        if not usable(r, m.n):
            rows.append(dict(**info, status="input_failed"))
            continue
        result = predict(r, m.n, m.law, q.x[0], True)
        rows.append(dict(**info, **result))
    return rows


def output():
    models = library()
    with Pool(3) as pool:
        rows = pool.map(run1, models.items())
    predicted = pd.DataFrame([v for g in rows for v in g])
    predicted["error_K"] = predicted.pred - predicted.observed
    predicted.to_csv(OUT / "predictions.csv", index=False)
    print(
        predicted.groupby("model").agg(
            {"pred": "count", "relative": "min", "slope": "max", "samples": "max"}
        )
    )
    return predicted


def evaluate(f):
    ctrl = c.errors(OUT.parent / "transfer" / "bridge")
    ref = ctrl["study38"]
    s = {
        k: {
            int(row.id): float(row.error_K)
            for row in g.itertuples()
            if row.status == "computed"
        }
        for k, g in f.groupby("model")
    }
    dataset = sorted(set(f.id))
    matched = sorted(set.intersection(*(set(v) for v in s.values())))
    lab = c.groups("source")
    broad = c.groups("provenance")
    groups = {
        "matched": matched,
        "all_possible": dataset,
        "eutectic": [i for i in dataset if input_for(i) in EUT],
        "stationary": [i for i in dataset if input_for(i) not in EUT],
        "source_distinct": [i for i in matched if lab[i] != lab[input_for(i)]],
        "provenance_distinct": [i for i in matched if broad[i] != broad[input_for(i)]],
        "binary_all_unused": [i for i in BINARY if i not in FEEDS],
        "ledger_unused": [i for i in c.IDS if i not in FEEDS],
    }
    agg = []
    by = []
    for k in ("study38", "SP", *s):
        for part, ids in groups.items():
            if k not in s:
                new = {i: ctrl[k][i] for i in ids}
                original = len(ids)
            else:
                new = {i: s[k].get(i, ref[i]) for i in ids}
                original = len(set(ids) & set(s[k]))
            agg.append(dict(n_native=original, **stats(new, k, ref, part)))
            if part == "all_possible":
                for j in FEEDS:
                    sub = {i: a for i, a in new.items() if input_for(i) == j}
                    by.append(
                        dict(
                            id=j,
                            n_native=len(sub)
                            if k not in s
                            else len(set(s[k]) & set(sub)),
                            **stats(sub, k, ref, contact(j).key),
                        )
                    )
    d = pd.DataFrame(agg)
    d.to_csv(OUT / "scores.csv", index=False)
    pd.DataFrame(by).to_csv(OUT / "by_edge.csv", index=False)
    print(
        d[d.panel == "matched"][
            [
                "model",
                "n",
                "rms_K",
                "equal_system_rms_K",
                "peak_K",
                "peak_id",
                "above40",
                "below10",
                "all_pass",
                "inside",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    f = output()
    evaluate(f)
