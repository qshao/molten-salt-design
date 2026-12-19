"""Allow temperature-dependent partial excess heat departures from Eq. 44."""

from every import certificate, P, pd, OUT, json, Pool
from assay import base
from itertools import product


def job(job):
    (ids, dx), B, U = job
    seq = [w for w in P if w.id in ids]
    certs = [certificate(seq, v, 24, dx, B, U) for v in P if v.id not in ids]
    return dict(train=ids, dx=dx, B=B, U=U, proofs=certs)


def run():
    designs = [(base, 0), (base + ["B8"], 0), (base + ["B8"], 0.001)]
    jobs = list(product(designs, [0, 25, 50, 100, 250, 500, 1000], [650, 800, 1013]))
    with Pool(5) as pool:
        proofs = pool.map(job, jobs)
    (OUT / "heat_stress.json").write_text(json.dumps(proofs))


if __name__ == "__main__":
    run()
