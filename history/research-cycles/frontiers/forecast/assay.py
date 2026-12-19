"""Independent nominal composition tolerance at every input and target."""

from every import P, certificate, json, OUT, Pool
from check_every import check, F
from itertools import combinations
import pandas as pd

base = "B3 B4 B7 B10 B11 B12 B13".split()


def job(arg):
    keep, delta = arg
    inputs = [v for v in P if v.id in keep]
    d = [certificate(inputs, v, 24, delta) for v in P if v.id not in keep]
    a = [
        check(z, True, F(str(delta))) for z in json.loads(json.dumps(d), parse_float=F)
    ]
    worst = max(a, key=lambda z: z["max_measurement_error"])
    return dict(
        train=" ".join(keep),
        delta=delta,
        n=len(keep),
        radius=worst["max_measurement_error"],
        target=worst["target"],
    ), d


def run():
    seq = [r.split() for r in pd.read_csv(OUT / "design_complete.csv").train]
    jobs = [
        (k, t) for k in seq for t in [0.0001, 0.00025, 0.0004, 0.0005, 0.001, 0.002]
    ]
    with Pool(5) as p:
        z = p.map(job, jobs)
    a = pd.DataFrame([v for v, d in z])
    a.to_csv(OUT / "assay.csv", index=False)
    print(a.round(6).to_string(index=False))
    (OUT / "assay.json").write_text(json.dumps(z))


if __name__ == "__main__":
    run()
