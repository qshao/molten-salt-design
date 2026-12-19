"""Verify simultaneous heat and phase bounds with no solver or grid approximations."""

from certify_basin import (
    points,
    iv,
    J,
    F,
    I,
    D,
    OUT,
    scale,
    norm,
    piecewise,
    coeff,
    R,
    fusion,
    csv,
    json,
)
from heats import X, H, U


def ideal(x, s, t):
    T = J(t)
    return iv.log(J(x if s else 1 - x)) + fusion(s, T) / (J(R) * T)


def check(label, part):
    rows = []
    n = int(label) if label.isdigit() else 8
    order = sorted(points, key=points.get)
    for key, s, sg, m in part["multipliers"]:
        assert sg in (-1, 1) and m > 0
        if key[0] == "H":
            j = int(key[1:])
            x = X[j]
            assert s == -1 and 0 <= j < 3
            rows.append([sg * m, x, x, R, F(0), -J(F(H[j] + sg * U[j], 1000))])
        else:
            x, t = points[key]
            t += sg * 2
            assert s in [0, 1]
            if sg == -1:
                assert s == int(order.index(key) >= n)
            rows.append([sg * m, x, F(s), 1000 / t, F(1), ideal(x, s, t)])

    def z(q):
        m, x, s, h, g, d = q
        return m * ((1 - s) * scale(x, 0) + s * scale(x, 1))

    def terms(q, j):
        m, x, s, h, g, d = q
        return [(m * q[j] * u, x, t) for u, t in [(1 - s, 0), (s, 1)] if u * q[j]]

    # Eliminate two free initial curvatures with independent nonzero coefficients.
    a = max((q for q in rows if q[4]), key=lambda q: abs(z(q)))
    b = max((q for q in rows if not q[4]), key=lambda q: abs(z(q)))
    if part["target"]:
        x0, s0, sg, t = part["target"]
        assert s0 in (-2, -1, 0, 1) and sg in [-1, 1] and 0 < x0 < 1
        if s0 == -1:
            rows.append([-F(sg), x0, x0, R, F(0), I(0)])
        elif s0 == -2:
            for j in [0, 1]:
                rows.append([F(sg * (1 - 2 * j)), x0, F(j), R, F(0), I(0)])
        else:
            rows.append([-F(sg), x0, F(s0), 1000 / t, F(1), ideal(x0, s0, t)])
    for q, j in [(a, 4), (b, 3)]:
        factor = 1 - sum(z(w) * w[j] for w in rows) / (z(q) * q[j])
        assert factor > 0
        q[0] *= factor
    Q = [norm([v for q in rows for v in terms(q, j)]) for j in (3, 4)]
    m = sum(J(q[0]) * q[-1] for q in rows)
    if not part["target"]:
        v = m / J(sum(Q))
        lower = D({7: "29.57", 8: "10.67714", 9: "64.39"}[n])
        assert v > J(lower), (label, v)
        return dict(name=label, kind="min L above", bound=str(v), check=float(lower))
    gap = m - 12 * J(sum(Q))
    if s0 >= 0:
        assert gap > 0, (label, gap)
        return dict(name=label, kind="positive margin", bound=str(gap), check=0)
    cap = {(-1, -1): "3.6968", (-1, 1): "-3.6661", (-2, -1): "-1.579", (-2, 1): "1.866"}
    limit = D(cap[s0, sg])
    assert -gap < J(limit), (label, gap)
    return dict(
        name=label, kind="signed target below", bound=str(-gap), check=float(limit)
    )


def fusionH(s, T):
    a, _, c, e, f = coeff[s]
    return a - c * T**2 - e * T + 2 * f / T


def witness(tab):
    h, g = [piecewise(tab[j]) for j in ["h", "g"]]
    for name in ["h", "g"]:
        assert max(map(abs, tab[name]["slopes"])) < D("10.6773")
    k = tab["h"]["start"]
    a = tab["h"]["knots"]
    assert k > 0
    for v, x, y in zip(tab["h"]["slopes"], a, a[1:]):
        k += v * (y - x)
        assert k > 0
    for s in (0, 1):
        # concave pure fusion enthalpies with minima at 600 K on [600,1100]
        assert fusionH(s, F(600)) + R * 1000 * h(s, F(1 - s)) > 0
    z = []
    for x, y, w in zip(X, H, U):
        m = R * 1000 * ((1 - x) * h(0, x) + x * h(1, x))
        assert abs(m - y) < w, (x, float(m))
        z.append(float(m))
    margin = []
    for key, (x, t) in points.items():
        for sg in (-1, 1):
            T = t + sg * 2
            for s in (0, 1):
                if sg == -1 and s != int(x > D(".58")):
                    continue
                m = -sg * (ideal(x, s, T) + J(g(s, x) + h(s, x) * 1000 / T))
                assert m > 0, (key, m)
                margin.append(m)
    print("heats J/mol", z)
    return dict(name="upper", kind="positive margin", bound=str(min(margin)), check=0)


def latent():
    # With endpoint zeros, h(.595) fixes a weighted mean of k with positive weights.
    # Therefore |k| <= 2 |h(.595)|/(.595*.405) + Lipschitz constant.
    k = 2 * F(3670, 1000) / (X[1] * (1 - X[1])) + 12 * R
    assert k < 131
    dx = D(".0019")
    span = D("1.866") * dx + k * dx**2 / 2
    assert span < D(".0038")
    low = D("-3.6968") - span
    up = D("-3.6661") + span
    floor = D("625.30")
    top = D("628.92")

    # mixture fusion with pure terminal crystals. Monotone for these T values.
    def pure(x, t):
        return (x * fusionH(1, t) + (1 - x) * fusionH(0, t)) / 1000

    lb = low + pure(D(".5839"), floor)
    ub = up + pure(D(".5805"), top)
    print("Hmix", float(low), float(up), "latent", float(lb), float(ub))
    assert lb > D("15.68") and ub < D("15.83")
    return [
        dict(name="fusion", kind="lower kJ/mol", bound=str(lb), check=float(lb)),
        dict(name="fusion", kind="upper kJ/mol", bound=str(ub), check=float(ub)),
    ]


def run():
    d = json.loads((OUT / "jointproof.json").read_text(), parse_float=F)
    cases = {
        "cold": (".58218", "625.30", -1, -1),
        "hot": (".5822", "628.92", 1, 1),
        "left": (".5805", "627.44", -1, 1),
        "right": (".5839", "627.05", 1, -1),
    }
    expected = {str(n): None for n in [7, 8, 9]}
    for name, (x, t, a, b) in cases.items():
        for s, sg in enumerate((a, b)):
            expected[name + str(s)] = [D(x), s, sg, D(t)]
    for s, name in [(-1, "H"), (-2, "dH")]:
        for sg in (-1, 1):
            expected[name + str(sg)] = [D(".582"), s, sg, 0]
    assert {key: r["target"] for key, r in d.items() if key != "solution"} == expected
    rows = [check(k, v) for k, v in d.items() if k != "solution"]
    for row in rows:
        print(row["name"], row["bound"][:25])
    rows.append(witness(d["solution"]))
    rows.extend(latent())
    with (OUT / "joint_checked.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    run()
