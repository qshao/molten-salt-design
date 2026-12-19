"""Overlapping cation exclusions, numerical pairs and system-level influence."""

import numpy as np
from context41 import DATA, IDS, OUT, save, tables, ORDER
from grouped import choose, all_metrics, load
from environments import catalog
from surfaces import variants


def run():
    pairs = load()
    e = {
        tag: {i: pairs[str(i), tag] for i in IDS}
        for tag in sorted({k for _, k in pairs})
    }
    base = e["study38"]
    pools = {
        "molecular": [tag for tag in catalog() if tag.startswith(("M", "T"))],
        "external": [tag for tag in variants() if tag.startswith("replace_")],
        "ablation": [tag for tag in variants() if tag.startswith(("drop_", "only_"))],
    }
    cation = []
    for ion in ORDER:
        test = [i for i in IDS if ion in DATA[i].s]
        train = [i for i in IDS if ion not in DATA[i].s]
        for pool, ls in pools.items():
            for gate in (True, False):
                tag = choose(e, ls, train, gate)
                cation.append(
                    dict(
                        ion=ion,
                        pool=pool,
                        gate=int(gate),
                        n_training=len(train),
                        **all_metrics({i: e[tag][i] for i in test}, tag, "test", base),
                    )
                )
        for tag in ("study38", "SP", "T12_assign", "T12_diff", "replace_NK-F"):
            cation.append(
                dict(
                    ion=ion,
                    pool="fixed",
                    gate="",
                    n_training=len(train),
                    **all_metrics({i: e[tag][i] for i in test}, tag, "test", base),
                )
            )
    save(OUT / "cation.csv", cation)
    paired = []
    items = []
    for tag in e:
        tab = list(tables())
        for i, s, a, x, t, w, src, mode, name, old in tab:
            err = pairs[i, tag]
            items.append(
                dict(
                    id=i,
                    system=s + "-" + a,
                    family=src,
                    mode=mode,
                    original=old,
                    model=tag,
                    observed=t,
                    prediction=t + err,
                    error=err,
                    width=w,
                    outside=max(0.0, abs(err) - w) if np.isfinite(w) else "",
                )
            )
            if mode != "heat":
                continue
            for j, sy, an, z, u, h, fam, m, table, _ in tab:
                if (
                    m != "cool"
                    or (sy, an, fam, table) != (s, a, src, name)
                    or max(abs(z - x)) > 1.0e-8
                ):
                    continue
                err2 = pairs[j, tag]
                assert abs(t + err - u - err2) < 1.0e-6
                paired.append(
                    dict(
                        model=tag,
                        family=src,
                        system=s + "-" + a,
                        heat=i,
                        cool=j,
                        heat_K=t,
                        cool_K=u,
                        cool_minus_heat=u - t,
                        min_max=abs(t - u) / 2,
                        prediction=t + err,
                        worst=max(abs(err), abs(err2)),
                        both_pass=int(max(abs(err), abs(err2)) < 10),
                        both_width=int(abs(err) <= w and abs(err2) <= h)
                        if np.isfinite(w + h)
                        else "",
                    )
                )
    save(OUT / "protocol_pairs.csv", paired)
    save(OUT / "numerical_rows.csv", items)
    print("pairs", sum(q["model"] == "study38" for q in paired))
    for r in cation:
        if r["pool"] == "external" and r["gate"]:
            print(r["ion"], r["n"], r["model"], r["delta_peak"])


if __name__ == "__main__":
    run()
