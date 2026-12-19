"""Certify the optimum among all feed subsets using only stored primal and dual data."""

from check_opponents import verify
from check_every import check
from certify_basin import F, D, points, OUT, json, csv
from itertools import combinations
from multiprocessing import Pool


def audit(z):
    target = z["name"]
    train = set(z["train"])
    L = z["L"]
    assert train < set(points) and target in set(points) - train
    (t, u), (s, v) = [verify(y, L, target, train) for y in z["sides"]]
    diff = s - t - D(".0002")
    assert diff > 16
    return dict(
        L=L,
        omit=" ".join(q for q in points if q not in train),
        target=target,
        cold=float(t),
        hot=float(s),
        gap_above=float(diff),
        margin=min(u, v),
    )


def export(tab, name):
    with (OUT / name).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(tab[0]))
        w.writeheader()
        w.writerows(tab)


def run(L):
    def data(d):
        return json.loads((OUT / f"design_{d}{L}.json").read_text(), parse_float=F)

    bounds = data("upper")
    given = set(bounds[0]["train"])
    assert sorted(set(points) - given) == sorted(c["key"] for c in bounds)
    assert all(set(c["train"]) == given and c["L"] == L for c in bounds)
    upper = [check(c, True) for c in bounds]
    assert max(r["max_measurement_error"] for r in upper) < 10
    export(upper, f"design_predict{L}.csv")
    witnesses = data("lower")
    assert all(z["L"] == L for z in witnesses)
    with Pool(5) as pool:
        lower = pool.map(audit, witnesses)
    export(lower, f"design_pairs{L}.csv")
    omissions = [set(r["omit"].split()) for r in lower]
    counts = []
    for n in range(15):
        seq = list(combinations(points, n))
        good = sum(all(set(a) & o for o in omissions) for a in seq)
        counts.append(
            dict(
                n=n,
                designs=len(seq),
                excluded=len(seq) - good,
                unresolved_or_success=good,
            )
        )
        if n < len(given):
            assert good == 0, (n, good)
    assert all(given & o for o in omissions)
    print(len(given), bounds[0]["train"], len(lower), counts[len(given)])
    export(counts, f"design_counts{L}.csv")


if __name__ == "__main__":
    run(24)
