"""Separate ideal and excess projections at the same 19 Study 39 geometries."""

import csv
import numpy as np
from review_checks import HERE, DATA, MODEL, R
from equilibrium import onset


def project():
    with (HERE / "diagnosis.csv").open() as f:
        cases = [r for r in csv.DictReader(f) if r["model"] == "baseline"]
    assert len(cases) == 19
    for case in cases:
        i = int(case["id"])
        q = DATA[i]
        b = np.array(q.x)
        t, x, phases, tol = onset(i)
        assert abs(t - float(case["solidus_K"])) < 1e-5
        full = MODEL(q.s, q.a, b, t) - MODEL(q.s, q.a, x, t)
        ideal = R * t * np.log(b / x)
        assert np.max(abs(sum(w * y for _, w, y in phases) - b)) < 1e-7
        values = np.array(
            [[(y - b) @ m for m in (full, ideal, full - ideal)] for _, _, y in phases]
        )
        assert abs(values[:, 0].max() - float(case["exchange_Jmol"])) < 1e-5
        for (k, w, y), (v, u, e) in zip(phases, values):
            assert abs(v - u - e) < 1e-7
            yield dict(
                id=i,
                phase=k,
                amount=w,
                model_Jmol=v,
                ideal_Jmol=u,
                excess_Jmol=e,
                model_leader=int(v >= values[:, 0].max() - 1e-6),
                ideal_leader=int(u >= values[:, 1].max() - 1e-6),
            )


if __name__ == "__main__":
    rows = list(project())
    with (HERE / "geometry.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    winners = [r for r in rows if r["model_leader"]]
    print(
        len(winners),
        sum(r["ideal_leader"] for r in winners),
        sum(abs(r["ideal_Jmol"]) > abs(r["excess_Jmol"]) for r in winners),
    )
