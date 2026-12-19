"""Exact signs for every assay stress, including two decisive sample counts."""

from check_design import OUT, F, D, json, verify, export, check, points, csv
from multiprocessing import Pool


def load(name):
    return json.loads((OUT / (name + ".json")).read_text(), parse_float=F)


def certificate(pair):
    row, certs = pair
    dx = row["delta"]
    train = row["train"].split()
    assert len(set(train)) == len(train) == row["n"]
    assert sorted(z["key"] for z in certs) == sorted(set(points) - set(train))
    assert all(
        z["train"] == [i for i in points if i in train] and z["L"] == 24 for z in certs
    )
    tab = [check(c, True, dx) for c in certs]
    radius = max(a["max_measurement_error"] for a in tab)
    assert abs(radius - float(row["radius"])) < 1.0e-8
    return [dict(**a, delta=float(dx), ids=row["train"]) for a in tab]


def run():
    pairs = []
    with open(OUT / "design_complete.csv") as f:
        options = {r["train"] for r in csv.DictReader(f)}
    for z in load("assay_pairs"):
        name = z["name"]
        dx = z["dx"]
        keep = z["train"]
        options.remove(" ".join(keep))
        assert z["L"] == 24 and name not in keep and dx == D(".0005")
        (t, u), (s, v) = [verify(y, 24, name, keep, dx) for y in z["sides"]]
        diff = s - t - D(".0002")
        assert diff > 16
        pairs.append(
            dict(
                train=" ".join(keep),
                dx=float(dx),
                target=name,
                cold=float(t),
                hot=float(s),
                gap_above=float(diff),
                margin=min(u, v),
            )
        )
    assert not options
    export(pairs, "assay_obstruction.csv")
    with Pool(5) as p:
        data = p.map(certificate, load("assay") + load("assay_eight"))
    export([r for a in data for r in a], "assay_checked.csv")
    for dx, n in [(0.0004, 7), (0.0005, 8), (0.001, 8)]:
        best = min(
            max(a["max_measurement_error"] for a in g)
            for g in data
            if g[0]["delta"] == dx and g[0]["train"] == n
        )
        assert best < 10
        print(dx, n, best)


if __name__ == "__main__":
    run()
