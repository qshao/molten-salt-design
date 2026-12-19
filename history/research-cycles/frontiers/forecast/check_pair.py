"""Verify outer exchange-voltage intervals from rational weights and piecewise quadratic kernels."""

from certify_basin import points, F, scale, J, D, iv, drive, norm, OUT, I, R, csv, json
from certify_joint import ideal, X, H, U
from multiprocessing import Pool
from functools import lru_cache


def bound(q):
    a, b, t, k, sg = q["target"]
    joint = k == "joint"
    assert joint or k == "basin"
    assert sg in [-1, 1] and 0 < a < b < 1
    order = sorted(points, key=points.get)
    data = []
    for key, s, sign, v in q["multipliers"]:
        assert v > 0 and sign in [-1, 1]
        if key.startswith("H"):
            i = int(key[1:])
            assert joint and 0 <= i < 3 and s == -1
            data.append([v * sign, X[i], X[i], R, 0, -J(F(H[i] + sign * U[i], 1000))])
        else:
            x, T = points[key]
            assert s in (0, 1) and (sign == 1 or s == int(order.index(key) >= 8))
            T += sign * 2
            data.append(
                [
                    v * sign,
                    x,
                    s,
                    1000 / T if joint else 0,
                    1,
                    ideal(x, s, T) if joint else drive(s, x, T),
                ]
            )
    cols = [4, 3] if joint else [4]

    def c(x):
        return x[0] * ((1 - x[2]) * scale(x[1], 0) + x[2] * scale(x[1], 1))

    piv = [
        max(
            (x for x in data if x[j] and (j == 4 or x[4] == 0)), key=lambda x: abs(c(x))
        )
        for j in cols
    ]
    for x, sign in [(a, -1), (b, 1)]:
        for s in (0, 1):
            base = ideal(x, s, t) if joint else drive(s, x, t)
            data.append(
                [-sg * sign * (2 * s - 1), x, s, 1000 / t if joint else 0, 1, base]
            )
    for j, r in zip(cols, piv):
        w = 1 - sum(c(v) * v[j] for v in data) / (c(r) * r[j])
        assert w > 0
        r[0] *= w

    def kernel(j):
        y = [
            (d * r[j] * v, x, h)
            for r in data
            for d, x, s, *_ in [r]
            for h, v in [(0, 1 - s), (1, s)]
            if v * r[j]
        ]
        return norm(y)

    gap = sum(J(d) * u for d, x, s, h, g, u in data) - J(
        sum(kernel(j) for j in cols)
    ) * (12 if joint else 24)
    result = -gap * J(R * t / D("96.485"))
    return (a, b, t, k, sg, result)


def check(job):
    q, v = job
    a, b, t, k, sg, y = bound(q)
    assert sg * J(v) + I(".001") > y, (q["target"], v, y)
    return dict(
        a=float(a),
        b=float(b),
        t=float(t),
        model=k,
        sign=sg,
        primal=float(v),
        outer=float(y.b) * sg,
        gap=float((y - sg * J(v)).b),
    )


def run(stem="pair", number=40):
    certs = json.loads((OUT / (stem + ".json")).read_text(), parse_float=F)
    with (OUT / (stem + ("_best" if stem == "four" else "") + ".csv")).open() as h:
        rows = list(csv.DictReader(h))
    assert len(certs) == 4 * len(rows) == 4 * number
    jobs = []
    for row in rows:
        for k in ["basin", "joint"]:
            for s, l in [(-1, "lo"), (1, "hi")]:
                q = certs[len(jobs)]
                t, dx, a, b = [D(row[v]) for v in ["t", "dx", "a", "b"]]
                assert q["target"] == [a - s * dx, b + s * dx, t, k, s]
                jobs.append((q, D(row[k + "_" + l])))
    with Pool(4) as p:
        r = p.map(check, jobs)
    with (OUT / (stem + "_checked.csv")).open("w") as h:
        w = csv.DictWriter(h, fieldnames=list(r[0]))
        w.writeheader()
        w.writerows(r)
    print(len(r), max(v["gap"] for v in r), min(v["gap"] for v in r))


if __name__ == "__main__":
    run()
    run("four", 10)
