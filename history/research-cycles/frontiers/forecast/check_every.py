"""Check outer temperatures and split rejections independently for each training set."""

from certify_basin import F, D, J, R, OUT, points, norm, scale, drive, json, csv
from multiprocessing import Pool


def ordered(ids, alt=False):
    order = sorted(ids, key=points.get)
    if alt:
        order = [{"B8": "B9", "B9": "B8"}.get(i, i) for i in order]

    def inc(u):
        return all(
            points[v][1] - points[w][1] <= 4
            for j, v in enumerate(u)
            for w in u[j + 1 :]
        )

    return order, [
        n for n in range(len(order) + 1) if inc(order[:n][::-1]) and inc(order[n:])
    ]


def verify(proof, train, n, L, extra=None, dx=0, B=0, U=800):
    seq = []
    for i, s, sign, m in proof["multipliers"]:
        assert i in train and sign in [-1, 1] and m > 0 and s in (0, 1)
        if sign < 0:
            assert s == int(train.index(i) >= n)
        x, t = points[i]
        seq.append((sign * m, x - sign * (2 * s - 1) * dx, s, t + sign * 2))
    j = max(range(len(seq)), key=lambda j: abs(seq[j][0] * scale(*seq[j][1:3])))
    if extra is not None:
        seq.append(extra)
    d = sum(m * scale(x, s) for m, x, s, t in seq)
    m, x, s, t = seq[j]
    z = m - d / scale(x, s)
    assert z * m > 0
    seq[j] = (z, x, s, t)
    width = norm([(m, x, s) for m, x, s, t in seq])
    rhs = sum(J(m) * drive(s, x, t) for m, x, s, t in seq)
    if B:
        assert B >= 0 and 600 <= U <= 1100
        rhs -= J(sum(abs(m) * B * abs(1 / F(t) - 1 / F(U)) / R for m, x, s, t in seq))
    assert rhs > J(L * width), (rhs, J(L * width))
    return float((rhs - J(L * width)).a)


def check(case, partial=False, dx=0, B=0, U=800):
    name = case["key"]
    xobs = points[name][0]
    L = case["L"]
    train = case["train"]
    assert name not in train and len(set(train)) == len(train)
    if not partial:
        assert set(train) == set(points) - {name}
    assert set(train) <= set(points) - {name}
    ids, split = ordered(train)
    assert [z["n"] for z in case["cases"]] == split
    assert dx >= 0
    overlaps = [
        (a, b) for a, b in zip(ids, ids[1:]) if points[b][0] - points[a][0] < 2 * dx
    ]
    if overlaps:
        assert overlaps == [("B9", "B8")]
        swapped, other = ordered(train, True)

        def signatures(u, cuts):
            return {frozenset(u[:i]) for i in cuts}

        assert signatures(swapped, other) <= signatures(ids, split)
    margins = []
    lows = []
    highs = []
    for scenario in case["cases"]:
        n = scenario["n"]
        if "excluded" in scenario:
            margins.append(verify(scenario["excluded"], ids, n, L, dx=dx, B=B, U=U))
            continue
        low = 600
        high = 600
        assert [r["target"][:2] for r in scenario["interval"]] == [
            [0, -1],
            [0, 1],
            [1, -1],
            [1, 1],
        ]
        for p in scenario["interval"]:
            s, sg, T = p["target"]
            t = T + sg * D(".0002")
            if t <= 600:
                if sg < 0:
                    continue
                t = F(600)
            assert t < 1100
            margins.append(
                verify(
                    p, ids, n, L, (-sg, xobs + sg * (2 * s - 1) * dx, s, t), dx, B, U
                )
            )
            if sg < 0:
                low = max(low, t)
            else:
                high = max(high, t)
        assert 600 <= low < high < 1100
        lows.append(low)
        highs.append(high)
    a = min(lows)
    b = max(highs)
    radius = (b - a) / 2 + 2
    if L <= D("17.505"):
        assert radius < 10
    if L <= D("22.21"):
        assert radius < 12
    mid = (a + b) / 2
    return dict(
        target=name,
        x=float(xobs),
        L=float(L),
        train=len(ids),
        tried=len(split),
        survive=len(lows),
        low=float(a),
        high=float(b),
        forecast=float(mid),
        obs=float(points[name][1]),
        error=float(mid - points[name][1]),
        max_measurement_error=float(radius),
        margin=min(margins),
    )


def run():
    certs = json.loads((OUT / "every.json").read_text(), parse_float=F)
    assert sorted((v["key"], v["L"]) for v in certs) == sorted(
        (i, L) for i in points for L in (16, 17, D("17.505"), D("22.21"), 24)
    )
    with Pool(4) as p:
        rows = p.map(check, certs)
    with (OUT / "every_checked.csv").open("w") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for L in [16, 17, D("17.505"), D("22.21"), 24]:
        v = [r for r in rows if r["L"] == float(L)]
        print(
            L,
            max(r["max_measurement_error"] for r in v),
            min(r["margin"] for r in v),
            max(abs(r["error"]) for r in v),
            (sum(r["error"] ** 2 for r in v) / 14) ** 0.5,
        )


if __name__ == "__main__":
    run()
