"""Replay the bound with no Study 38 liquid inputs and all four temperatures free."""

from heat_box import Bounded, Mixture, OUT, pd, json
import argparse


def run(replay=False):
    fn = OUT / "enthalpy_proof.json"
    saved = json.loads(fn.read_text()) if replay else []
    summary = []
    for j, (B, n) in enumerate([(0, 9), (2000, 8), (5000, 6), (8000, 5), (10000, 5)]):
        o = Bounded(n=n, energy=B, lo=-10, hi=10, rad=10)
        a = Mixture(o)
        if replay:
            data = saved[j]
            assert data["B"] == B and data["n"] == n
            proof = data["proof"]
        else:
            proof, fail = a.generate()
            assert proof is not None, fail
            saved.append(dict(B=B, n=n, proof=proof))
        r = a.verify(proof)
        item = dict(
            B_J_mol=B,
            n=n,
            counts=len(a.C),
            directions=len(r),
            residual_max=r.residual.max(),
            min_dual=r[r.kind == "dual"].margin.min(),
            **{"d" + str(i): float(v.mid) for i, v in enumerate(a.d)},
        )
        summary.append(item)
        print(item, flush=True)
    if not replay:
        fn.write_text(json.dumps(saved, separators=(",", ":")) + "\n")
    pd.DataFrame(summary).to_csv(OUT / "enthalpy_checked.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
