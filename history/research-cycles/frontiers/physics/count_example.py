"""Sharpness controls for a single two-feed question at one temperature."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from equal import Pair, faces, grouped, OUT, DATA, N, base, states
from integer import counts, constants, system, structure
from check_equal import (
    I,
    dec,
    ip,
    table,
    prepare,
    down,
    up,
    dot,
    exp,
    log,
    minus,
    plus,
    drives,
    mix,
    temp,
)


def select(o, n, binary, q):
    C = counts(n)
    P, Q = grouped(o.p, o.x, n, *(faces(o) if binary else ()))
    A = system(C, binary)
    b = constants(C, P, Q, binary)
    D = np.array(C)[:, :2] - n * o.y[:2]
    s = np.exp(D @ q)
    B = np.vstack([A, D.T * s])
    r = linprog(
        s,
        A_eq=B,
        b_eq=np.r_[b, 0.0, 0.0],
        bounds=(1e-15, None),
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-10,
            "dual_feasibility_tolerance": 1e-10,
        },
    )
    assert r.success
    active = np.flatnonzero(r.x > 1e-14)
    assert len(active) == len(B)
    return active.tolist()


def solve(A, b):
    # Interval Gauss-Jordan with a fixed pivot choice, checking all pivots.
    n = len(b)
    R = [list(row) + [v] for row, v in zip(A, b)]
    for k in range(n):
        i = max(range(k, n), key=lambda i: down(abs(R[i][k])))
        R[i], R[k] = R[k], R[i]
        q = R[k][k]
        assert abs(q) > 0
        R[k][k:] = [v / q for v in R[k][k:]]
        for j in range(n):
            if j == k:
                continue
            t = R[j][k]
            R[j][k:] = [v - t * w for v, w in zip(R[j][k:], R[k][k:])]
    return [row[-1] for row in R]


def verify(data):
    o = Pair()
    n = data["n"]
    binary = data["binary"]
    q = ip(data["q"])
    C = counts(n)
    active = data["active"]
    T, U, t, x, y, p, offset, F, B = prepare(o)
    P, Q = table(p, x, n, *((F, B) if binary else ()))
    from integer import class_id

    A = [
        [I(int(class_id(c, binary) == g)) * (1 if k < 0 else I(c[k]) / n) for c in C]
        for g, k in structure(C, binary)
    ]
    b = constants(C, P, Q, binary)
    W = [exp(dot(q, c[:2])) for c in C]
    for j in range(2):
        A.append([w * (c[j] - n * y[j]) for w, c in zip(W, C)])
        b.append(I(0))
    assert len(A) == len(active) == len(set(active))
    inactive = set(range(len(C))) - set(active)
    floor = I("1e-15")
    R = solve(
        [[r[i] for i in active] for r in A],
        [v - floor * sum(r[i] for i in inactive) for r, v in zip(A, b)],
    )
    assert min(R) > floor
    prob = [floor] * len(C)
    for j, r in zip(active, R):
        prob[j] = r
    den = dot(W, prob)
    z = [v - log(den) / n for v in [*q, I(0)]]
    py = plus(p, z)
    lo = drives(o.s, py, U)
    high = temp(751) + 10
    shift = minus(mix(o.s, y, high), mix(o.s, y, U))
    hi = drives(o.s, plus(py, shift), high)
    assert lo["N"] > 0 and max(hi.values()) < 0
    assert all(v < 0 for k, v in lo.items() if k != "N")
    weights = [a / exp(dot(v, p)) for a, v in zip(prob, C)]
    for k in range(3):
        assert 1 in weights[C.index(tuple(n * int(i == k) for i in range(3)))]
    table_rows = []
    for c, a, w in zip(C, prob, weights):
        table_rows.append(
            dict(
                n=n,
                N=c[0],
                K=c[1],
                Cs=c[2],
                mass_min=down(a),
                mass_max=up(a),
                log_weight_low=down(log(w)),
                log_weight_high=up(log(w)),
            )
        )
    return dict(
        n=n,
        binary=binary,
        min_mass=down(min(prob)),
        min_active=down(min(R)),
        low=down(lo["N"]),
        high=up(max(hi.values())),
        **{"delta_" + k: up(v) for k, v in zip(N, z)},
    ), table_rows


def run():
    examples = []
    for n, binary, q in [(5, False, [0.43, -0.15]), (16, True, [0.51, 0.14])]:
        active = select(Pair(), n, binary, q)
        examples.append(dict(n=n, binary=binary, q=q, active=active))
    path = OUT / "count_support.json"
    path.write_text(json.dumps(examples, indent=1) + "\n")
    summary = []
    weights = []
    for e in json.loads(path.read_text()):
        r, w = verify(e)
        summary.append(r)
        weights.extend(w)
    df = pd.DataFrame(summary)
    print(df.to_string(index=False))
    df.to_csv(OUT / "count_examples.csv", index=False)
    pd.DataFrame(weights).to_csv(OUT / "count_weights.csv", index=False)


if __name__ == "__main__":
    run()
