"""Check a finite entropy-spread exclusion using outward interval arithmetic.

The certificate is a list of valid inequalities and nonnegative multipliers.
No LP, exponential-cone routines or their stored objective values are used here.
"""

import json
from collections import defaultdict
from decimal import Decimal
from functools import lru_cache
import pandas as pd
from interval import (
    I,
    IR,
    N,
    OUT,
    temp,
    feed,
    log,
    sqrt,
    dot,
    times,
    plus,
    minus,
    mix,
    inv,
    diff,
    drives,
    limit,
    down,
    up,
)

U = temp(751) - 10
X = {i: feed(i) for i in (15, *range(749, 756))}
P = plus(minus(inv(N, temp(15)), mix(N, X[15], temp(15))), mix(N, X[15], U))
caps = {"N": "0", "NK": "0.05", "KC": "0.25"}


def KL(y, x):
    return sum(v * log(v / w) for v, w in zip(y, x) if v > 0)


def preliminary():
    x, y = X[15], X[751]
    b = [I(".6"), I(".4")]
    mb = (dot(b, mix("KC", b, U)) - dot(b, P[1:])) / KL(b, x[1:])
    assert mb < I(".51")
    r = [sqrt(a * b) for a, b in zip(x, y)]
    rho = sum(r)
    z = []
    for i in range(3):
        a = rho + (1 - rho * rho) / (2 * r[i])
        ell = log(y[i] / x[i])
        z.append(ell / 2 + log(a + sqrt(a * a - 1)))
        assert z[i] > ell and z[i] > 0
    D = drives(N, plus(P, times(I("10.2"), z)), U)
    assert max(v for k, v in D.items() if k != "N") < 0
    assert limit(I(0))[0] > I("6.05212")
    return dict(
        m_upper=up(mb),
        min_M=down(limit(I(0))[0]),
        **{"drive_" + k: up(v) for k, v in D.items() if k != "N"},
    )


@lru_cache(None)
def change(i, sign):
    T = temp(i) + sign * 10
    return plus(minus(mix(N, X[i], T), mix(N, X[i], U)), diff(N, T))


@lru_cache(None)
def row(label, kappa):
    """Return A,P coefficients, b,t coefficient and c in A.P+b t+c<=0."""
    k = I(kappa)
    kind, i, *args = label
    assert i in X
    B = I(0)
    C = I(0)
    if kind == "cross":
        j, *v = args
        assert j in X and len(v) == 3
        v = list(map(I, v))
        assert min(v) > 0
        v = times(1 / sum(v), v)
        C = KL(v, X[j]) - k * KL(v, X[i])
        A = [(j, v), (i, times(-1, v))]
    elif kind == "edge":
        omit, side, u = args
        assert omit in (0, 1, 2) and side in (-1, 1)
        pair = N.replace(N[omit], "")
        u = I(u)
        assert 0 <= u <= 1
        v = [u, 1 - u]
        if min(v) > 0:
            B = -side * dot(v, mix(pair, v, U))
        v.insert(omit, I(0))
        C = (1 if side == 1 else -k) * KL(v, X[i])
        A = [(i, times(side, v))]
    else:
        assert kind in ("high", "low") and i != 15
        sign = 1 if kind == "high" else -1
        key, u, *mids = args
        assert Decimal(0) <= Decimal(u) <= Decimal(caps[key])
        u = I(u)
        H = {"NK": 24770, "KC": 10448, "N": 0}[key]
        w = {"NK": [u, 1 - u, 0], "KC": [0, u, 1 - u], "N": [1, 0, 0]}[key]
        entropy = 0
        if mids and mids[0] is not None:
            assert kind == "low" and key != "N"
            mid = I(mids[0])
            assert 0 < mid < 1
            entropy = -u * log(mid) - (1 - u) * log(1 - mid)
        elif u > 0:
            entropy = -u * log(u) - (1 - u) * log(1 - u)
        A = [(i, times(sign, w))]
        B = sign * (
            dot(w, change(i, sign)) - H * u / (IR * (temp(i) + sign * 10)) + entropy
        )
    return A, B, C


def verify(block, kappa):
    k = I(kappa)
    assert 1 < k < 20
    coeff = defaultdict(lambda: [I(0)] * 3)
    b = I(0)
    c = I(0)
    test = []
    for part in block["constraints"]:
        a = I(part["weight"])
        assert a > 0
        label = tuple(part["label"])
        if label[0] == "low":
            if label[1] == 750:
                assert label[2] == block["key"]
                test.append((Decimal(label[3]), label[4]))
            else:
                assert label[1:3] == (751, "N")
        A, B, C = row(label, kappa)
        for i, v in A:
            if i == 15:
                b += a * dot(P, v)
            else:
                coeff[i] = plus(coeff[i], times(a, v))
        b += a * B
        c += a * C
    # Exact cancellation is unnecessary. Use -k ln(1/x_ik) <= P_ik <=0
    # from the pure faces. t <= k/6.05212 from the preliminary test.
    penalty = sum(
        k * dot(list(map(abs, r)), [-log(v) for v in X[i]]) for i, r in coeff.items()
    )
    slack = c - penalty - abs(b) * k / I("6.05212")
    assert slack > 0, (block["lo"], block["hi"], slack)
    assert len(test) == 1
    return test[0], dict(
        key=block["key"],
        lo=block["lo"],
        hi=block["hi"],
        endpoint=str(test[0][0]),
        margin=down(slack),
        residual=up(penalty + abs(b) * k / I("6.05212")),
        terms=len(block["constraints"]),
    )


def verify_all(table):
    out = []
    panels = defaultdict(lambda: defaultdict(list))
    for rec in table["proof"]:
        test, r = verify(rec, table["cap"])
        sub = Decimal(r["lo"]), Decimal(r["hi"])
        panels[r["key"]][sub].append(test)
        out.append(r)
    assert set(panels) == set(caps)
    for key, blocks in panels.items():
        start = Decimal(0)
        for (a, b), tests in sorted(blocks.items()):
            assert a == start and b >= a
            assert {u for u, mid in tests} == {a, b}
            if a != b:
                assert len({mid for u, mid in tests}) == 1 and tests[0][1] is not None
            start = b
        assert start == Decimal(caps[key])
    return pd.DataFrame(out)


def run():
    info = preliminary()
    print(info)
    table = json.loads((OUT / "cover.json").read_text(), parse_float=str)
    df = verify_all(table)
    print(
        df.groupby("key").agg(
            {"margin": "min", "residual": "max", "terms": ["max", "count"]}
        )
    )
    df.to_csv(OUT / "cover_checked.csv", index=False)
    info.update(
        cap=table["cap"], endpoints=len(df), minimum_margin=float(df.margin.min())
    )
    (OUT / "cover_summary.json").write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    run()
