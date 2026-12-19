"""Exhaustive classification at seven, independent of the numerical search."""

from check_design import audit, export, OUT, json, points, F, check, combinations, csv
from statistics import mean


def run():
    tab = json.loads((OUT / "design_other.json").read_text(), parse_float=F)
    assert all(z["L"] == 24 for z in tab["pairs"])
    pairs = [audit(z) for z in tab["pairs"]]
    export(pairs, "design_other_pairs.csv")
    with open(OUT / "design_pairs24.csv") as f:
        pairs += list(csv.DictReader(f))
    omissions = [set(r["omit"].split()) for r in pairs]
    valid = [k for k in combinations(points, 7) if all(set(k) & a for a in omissions)]
    rec = []
    for proofs in tab["upper"]:
        order = tuple(proofs[0]["train"])
        valid.remove(order)
        assert sorted(set(points) - set(order)) == sorted(c["key"] for c in proofs)
        assert all(set(c["train"]) == set(order) and c["L"] == 24 for c in proofs)
        rows = [check(c, True) for c in proofs]
        radius = max(r["max_measurement_error"] for r in rows)
        assert radius < 10
        rec.append(
            dict(
                train=" ".join(order),
                max_radius=radius,
                rms=mean(r["error"] ** 2 for r in rows) ** 0.5,
                worst=max(abs(r["error"]) for r in rows),
                inside=sum(abs(r["error"]) <= 2 for r in rows),
            )
        )
    assert not valid
    export(rec, "design_complete.csv")


if __name__ == "__main__":
    run()
