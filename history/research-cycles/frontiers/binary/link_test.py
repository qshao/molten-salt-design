"""Forecast unused binary measurements and the separate Basin check."""

from link_law import library, contact, EUT, OUT, c, np, pd
from edge_contact import HERE, BINARY, R
from edge_screen import input_for, stats
from count_law import library as groups, usable
from multiprocessing import Pool


def items():
    out = {k: v for k, v in c.ps.controls().items()}
    return {**out, **library(), **groups()}


def feeds():
    a = []
    for i in BINARY:
        j = input_for(i)
        if j not in EUT or j == i:
            continue
        q = c.DATA[i]
        a.append((i, j, q.x[0], q.t, q.width))
    return a


def basin():
    f = pd.read_csv(
        HERE.parents[1] / "cycle3" / "results" / "basin_temperatures.csv",
        low_memory=False,
    )
    f = f.iloc[:16]
    assert f.id.tolist() == list(range(16))
    return [(int(v.id), 7, 1 - v.xK, v.obs, 2.0) for v in f.iloc[1:15].itertuples()]


def calc(task):
    k, m, obs, group = task
    records = []
    for i, j, x, t, w in obs:
        r = contact(j)
        X = np.array([x, 1 - x])
        T, s = c.tr.upper(m, r.s, r.a, X)
        z = m.state(r.s, r.a, X, T)
        d = c.tangent(X)
        rel = 1 + (d.T @ z.h @ d)[0, 0] / (R * T)
        records.append(
            dict(
                model=k,
                group=group,
                id=i,
                contact=j,
                system=r.key,
                x=x,
                observed=t,
                predicted=T,
                error_K=T - t,
                phase=s,
                gex=z.g,
                Hex=z.enthalpy,
                Cpex=z.cp,
                relative=rel,
                width=w,
            )
        )
    return records


def run():
    tasks = [
        (k, m, f, group)
        for group, f in [("unused", feeds()), ("basin", basin())]
        for k, m in items().items()
    ]
    with Pool(3) as pool:
        rows = pool.map(calc, tasks)
    allrows = pd.DataFrame([v for r in rows for v in r])
    allrows.to_csv(OUT / "all_links.csv", index=False)
    res = []
    separate = []
    b = []
    source = c.groups("source")
    ref = c.errors(OUT.parent / "transfer" / "bridge")["study38"]
    for (k, gr), r in allrows.groupby(["model", "group"]):
        if gr == "basin":
            v = abs(r.error_K)
            b.append(
                dict(
                    model=k,
                    n=len(r),
                    rms=np.mean(v**2) ** 0.5,
                    peak=max(v),
                    below10=sum(v < 10),
                    inside=sum(v <= 2.0),
                )
            )
            continue

        def record(f, label):
            return stats(dict(zip(f.id, f.error_K)), k, ref, label)

        res.append(record(r, "all"))
        res.append(
            record(r[r.id.map(source) != r.contact.map(source)], "different_hint")
        )
        for key, v in r.groupby("system"):
            separate.append(record(v, key))
    pd.DataFrame(separate).to_csv(OUT / "link_edges.csv", index=False)
    pd.DataFrame(b).to_csv(OUT / "basin.csv", index=False)
    f = pd.DataFrame(res)
    f.to_csv(OUT / "link_scores.csv", index=False)
    print(
        f[f.panel == "all"]
        .sort_values("peak_K")[
            [
                "model",
                "rms_K",
                "equal_system_rms_K",
                "peak_K",
                "peak_id",
                "above40",
                "below10",
                "inside",
            ]
        ]
        .head(18)
        .round(2)
        .to_string(index=False)
    )
    print(pd.DataFrame(b).sort_values("peak").head(7).round(2))


if __name__ == "__main__":
    run()
