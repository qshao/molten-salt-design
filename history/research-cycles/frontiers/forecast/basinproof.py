"""Generate lower/upper witnesses for the 14 Basin interior compositions."""

from unknown import rows, consistent, make, contact, listing, splits, np, pd, OUT
from sharpen import knots, improve
import json
from shape import Ineq

P = [v for v in listing(7) if v.source == "Basin"]
r = contact(7)
cases = [
    ("cold", 0.58209, 625.39, [-1, -1]),
    ("hot", 0.58146, 628.24, [1, 1]),
    ("left", 0.58054, 627.43, [-1, 1]),
    ("right", 0.58308, 626.36, [1, -1]),
]


def weights(target, vec, con):
    v = np.maximum(0.0, vec)
    # Preserve sign and tiny missing terms may be repaired by the checker.
    v[v < max(v) * 1.0e-10] = 0.0
    return dict(
        target=target,
        multipliers=[(w.id, w.s, w.sign, float(a)) for w, a in zip(con, v) if a > 0],
    )


def generate():
    data = {}
    for s in splits(P, 2.0):
        n = sum(1 - i for v, i in s)
        con = rows(r, s, "cal", 2.0)
        o, z = consistent(con, tol=1e-10)
        assert z.solved
        data[str(n)] = weights(None, o.multipliers[1:], con)
        print(n, z.obj)
        if n != 8:
            continue
        tight = rows(r, s, "cal", 1.99999)
        a, y = consistent(tight, tol=1.0e-10)
        (info, ext, vec, t, q), steps = improve(tight, knots(a, y))
        print(info)
        data["solution"] = dict(
            knots=t.tolist(), start=vec[0], slopes=(vec[1:-1] - vec[-1]).tolist()
        )
        for label, x, T, sg in cases:
            for side, sign in enumerate(sg):
                a = make(r, x, "cal", 24.0, con)
                z = a.solve(-sign * a.value(x, side), 1.0e-10)
                assert z.solved
                data[label + str(side)] = weights(
                    (x, side, sign, T), a.multipliers[1:], con
                )
    (OUT / "basinproof.json").write_text(json.dumps(data, indent=1))


if __name__ == "__main__":
    generate()
