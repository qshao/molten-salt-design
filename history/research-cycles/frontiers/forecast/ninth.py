"""One or more extra inputs under simultaneous assay and heat stresses."""

from heat_stress import job, base, P, OUT, Pool, product, json
from itertools import combinations


def run():
    eight = base + ["B8"]
    keys = [v.id for v in P if v.id not in eight]
    choices = [
        (eight + list(a), 0.001) for n in (1, 2, 3) for a in combinations(keys, n)
    ]
    with Pool(5) as pool:
        proof = pool.map(job, list(product(choices, [25, 50, 100, 250], [800])))
    (OUT / "ninth.json").write_text(json.dumps(proof))


if __name__ == "__main__":
    run()
