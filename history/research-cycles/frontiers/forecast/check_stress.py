"""Verify every heat stress directly from signed inequalities."""

from check_every import F, D, OUT, points, json, check, Pool
from check_design import export


def audit(z):
    ids = set(z["train"])
    assert sorted(set(points) - ids) == sorted(c["key"] for c in z["proofs"])
    assert all(c["L"] == 24 and set(c["train"]) == ids for c in z["proofs"])
    rows = [check(c, True, z["dx"], z["B"], z["U"]) for c in z["proofs"]]
    peak = max(rows, key=lambda r: r["max_measurement_error"])
    return dict(
        n=len(ids),
        dx=float(z["dx"]),
        B=z["B"],
        U=z["U"],
        radius=peak["max_measurement_error"],
        target=peak["target"],
        worst=max(abs(r["error"]) for r in rows),
        count=sum(r["max_measurement_error"] < 10 for r in rows),
    )


def run():
    p = json.loads((OUT / "heat_stress.json").read_text(), parse_float=F)
    assert len(p) == 63
    with Pool(5) as pool:
        rows = pool.map(audit, p)
    export(rows, "heat_stress.csv")


if __name__ == "__main__":
    run()
