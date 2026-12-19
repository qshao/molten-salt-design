"""Evidence table for simultaneous composition, window and caloric stresses."""

from centered import Stress, Centered, OUT, json, pd
from dataclasses import asdict
import argparse


def run(replay):
    fn = OUT / "joint_proof.json"
    data = json.loads(fn.read_text()) if replay else []
    rows = []
    for j, (band, cap) in enumerate(
        [(0, 7), (2000, 5), (5000, 5), (8000, 4), (10000, 3)]
    ):
        o = Stress(n=cap, energy=band)
        a = Centered(o)
        if replay:
            assert json.loads(json.dumps(asdict(o))) == data[j]["trial"]
            proof = data[j]["proof"]
        else:
            proof, fail = a.generate()
            assert proof is not None, fail
            data.append(dict(trial=asdict(o), proof=proof))
        r = a.verify(proof)
        rec = dict(
            B=band,
            n=cap,
            counts=len(a.C),
            constraints=len(a.B),
            segments=len(r),
            min_margin=r[r.kind == "dual"].margin.min(),
            max_residual=r.residual.max(),
        )
        rows.append(rec)
        print(rec, flush=True)
    if not replay:
        fn.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    pd.DataFrame(rows).to_csv(OUT / "joint.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
