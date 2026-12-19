"""Generate or replay finite variable-size group proofs."""

import json
import argparse
from dataclasses import asdict
from pathlib import Path
from mixed import Trial, Mixture, OUT, pd


def cases():
    yield "pure", Trial(n=4, edges=())
    yield "KF-CsF", Trial(n=7, edges=(5,))
    yield "two", Trial(n=13)
    yield "two_5kJ", Trial(n=12, band=5000)
    yield "two_10kJ", Trial(n=10, band=10000)
    yield "binary_range", Trial(n=11, rad=10)
    yield "binary_range_5kJ", Trial(n=10, rad=10, band=5000)
    yield "binary_range_10kJ", Trial(n=9, rad=10, band=10000)
    cuts = [-10, -9, -7.5, -5, 0, 10]
    for a, b in zip(cuts, cuts[1:]):
        yield "all_ranges", Trial(n=10, rad=10, lo=a, hi=b)
    yield "all_ranges_5kJ", Trial(n=8, rad=10, lo=-10, hi=10, band=5000)


def run(replay):
    path = OUT / "mixed_certificates.json"
    recs = []
    data = []
    results = []
    if replay:
        data = json.loads(path.read_text())
    for j, (case, o) in enumerate(cases()):
        a = Mixture(o)
        if replay:
            r = data[j]
            assert r["case"] == case and r["trial"] == json.loads(json.dumps(asdict(o)))
            proof = r["proof"]
        else:
            proof, failed = a.generate()
            assert proof is not None, (case, o, failed)
            data.append(dict(case=case, trial=asdict(o), proof=proof))
        df = a.verify(proof)
        df["case"] = case
        df["slab"] = j
        results.append(df)
        rec = dict(
            case=case,
            slab=j,
            **asdict(o),
            counts=len(a.C),
            intervals=len(df),
            min_dual=df[df.kind == "dual"].margin.min(),
            max_residual=df.residual.max(),
        )
        recs.append(rec)
        print(j, case, o.n, len(a.C), len(df), rec["min_dual"], flush=True)
    if not replay:
        path.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    tab = pd.DataFrame(recs)
    assert len(tab) == len(data)
    for key, g in tab.groupby("case"):
        if key.startswith("all_ranges"):
            assert (list(g.lo) + [10]) == ([-10] + list(g.hi))
    tab.to_csv(OUT / "mixed_summary.csv", index=False)
    pd.concat(results).to_csv(OUT / "mixed_checks.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
