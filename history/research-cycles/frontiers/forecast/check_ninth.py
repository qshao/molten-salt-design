"""Check every heat/assay scenario with 9, 10 and 11 input observations."""

from check_stress import audit, F, OUT, Pool, json, export
from itertools import combinations, product


def run():
    p = json.loads((OUT / "ninth.json").read_text(), parse_float=F)
    choices = ["B1", "B2", "B5", "B6", "B9", "B14"]
    ids = [tuple(a) for n in (1, 2, 3) for a in combinations(choices, n)]
    assert [(tuple(z["train"][8:]), z["B"]) for z in p] == list(
        product(ids, [25, 50, 100, 250])
    )
    assert all(
        z["train"][:8] == ("B3 B4 B7 B10 B11 B12 B13 B8".split())
        and z["dx"] == F(1, 1000)
        and z["U"] == 800
        for z in p
    )
    with Pool(5) as pool:
        rows = pool.map(audit, p)
    for z, r in zip(p, rows):
        r["additional"] = " ".join(z["train"][8:])
    export(rows, "ninth.csv")
    for n, B in product([9, 10, 11], [25, 50, 100, 250]):
        u = [r for r in rows if r["n"] == n and r["B"] == B]
        a = min(u, key=lambda r: r["radius"])
        print(
            n, B, len(u), sum(r["radius"] < 10 for r in u), a["additional"], a["radius"]
        )


if __name__ == "__main__":
    run()
