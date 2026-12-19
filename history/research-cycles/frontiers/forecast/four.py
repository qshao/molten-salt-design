"""Experimental design for distinguishing two fixed laws and two diagnostic classes."""

from pair import proof, levels, OUT, pd, np
from heatlaw import build
from jointproof import S
from local import R
from pair import contrast, delta
from itertools import combinations
from multiprocessing import Pool
import json


def distance(a, b):
    return max(b[0] - a[1], a[0] - b[1])


def score(q, kinds):
    pairs = list(combinations(kinds, 2))
    y, i, j = min((distance(q[k], q[h]), k, h) for k, h in pairs)
    return (y, i + "_" + j)


def shared(a, b, t, sg, tol, kind, scale=1.0, cap=12.0):
    o, h, g, v, _ = build(S[1], tol, kind, 0.0, 0.0, scale, more=[a, b])
    o.ge(cap - v)
    obj = contrast(h, a, b) * 1000 / t + contrast(g, a, b)
    z = o.solve(-sg * obj, 1.0e-9)
    if not z.solved:
        z = o.solve(-sg * obj, 1.0e-7)
    assert z.solved, z.status
    return (delta(b, t, "ideal") - delta(a, t, "ideal") - sg * z.obj) * R * t / 96.485


def one(job, save=False):
    a, b, t, dx = job
    u = {k: levels(a, b, dx, t, k) for k in ["mol", "sp"]}
    keys = ["mol", "sp", "basin", "joint"]
    proofs = []
    for k in keys[2:]:
        u[k] = []
        for s in [-1, 1]:
            val, c = proof(round(a - s * dx, 7), round(b + s * dx, 7), t, k, s)
            u[k].append(val)
            proofs.append(c)
    if save:
        return proofs
    tol, pair = score(u, keys)
    return dict(
        t=t,
        dx=dx,
        a=a,
        b=b,
        sep=tol,
        tolerance=tol / 2,
        closest=pair,
        **{k + "_" + s: v for k in keys for s, v in zip(["lo", "hi"], u[k])},
    )


def run():
    t = 1070.51
    grid = np.round(np.arange(0.30, 0.9501, 0.025), 3)
    seq = [(a, b, t, 0.001) for a, b in combinations(grid, 2)]
    with Pool(4) as p:
        q = pd.DataFrame(p.map(one, seq))
    q.to_csv(OUT / "four.csv", index=False)
    best = q.sort_values("sep", ascending=False)
    print(best.head(6).round(3).to_string(index=False))
    a, b = map(float, best.iloc[0][["a", "b"]])
    tests = []
    certs = []
    for T in [913.15, t]:
        for dx in [0.0, 0.0005, 0.001, 0.002, 0.005]:
            job = a, b, T, dx
            v = one(job)
            certs.extend(one(job, True))
            for name, scale in [("shared", 1.0), ("contrast", 1.0), ("quoted", 1.25)]:
                key = name + str(scale)
                v[key + "_lo"], v[key + "_hi"] = [
                    shared(
                        round(a - s * dx, 7),
                        round(b + s * dx, 7),
                        T,
                        s,
                        2.0,
                        name,
                        scale,
                    )
                    for s in [-1, 1]
                ]
            tests.append(v)
    B = pd.DataFrame(tests)
    B.to_csv(OUT / "four_best.csv", index=False)
    print(B.round(2).to_string(index=False))
    (OUT / "four.json").write_text(json.dumps(certs))


if __name__ == "__main__":
    run()
