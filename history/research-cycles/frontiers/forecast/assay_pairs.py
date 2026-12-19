"""Recover physical counterexamples by saturating selected input composition allowances."""

from assay import base, P, json, OUT, pd, job
from opponents import extreme


def sides(keep, dx, goal):
    from every import certificate

    record = certificate(
        [a for a in P if a.id in keep], next(b for b in P if b.id == goal), 24, dx
    )
    witnesses = []
    for d in (-1, 1):
        sols = []
        for case in record["cases"]:
            if "interval" not in case:
                continue
            n = case["n"]
            split = 0.583 if n == 5 else 0.575
            for p in case["interval"]:
                side = p["target"][0]
                if p["target"][1] != d:
                    continue
                shifts = {goal: (2 * side - 1) * d * dx}
                for i, s, sg, m in sorted(p["multipliers"], key=lambda a: a[3]):
                    shifts[i] = -sg * (2 * s - 1) * dx
                try:
                    z = extreme(goal, 24, d, keep, 160, split, shifts, side)
                except AssertionError:
                    continue
                sols.append(dict(**z, shift=shifts))
        assert sols
        witnesses.append(max(sols, key=lambda y: d * y["T"]))
    print(keep, goal, dx, witnesses[1]["T"] - witnesses[0]["T"])
    return dict(name=goal, L=24, dx=dx, train=keep, sides=witnesses)


def run():
    t = []
    for row in pd.read_csv(OUT / "design_complete.csv").itertuples():
        k = row.train.split()
        t.append(sides(k, 0.0005, "B8" if "B7" in k else "B7"))
    (OUT / "assay_pairs.json").write_text(json.dumps(t))
    a = []
    for add in ["B8", "B9", "B6", "B5"]:
        for dx in [0.0005, 0.001, 0.002]:
            q, z = job((base + [add], dx))
            print(q)
            a.append((q, z))
    (OUT / "assay_eight.json").write_text(json.dumps(a))


if __name__ == "__main__":
    run()
