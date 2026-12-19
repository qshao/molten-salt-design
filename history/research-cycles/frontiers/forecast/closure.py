"""Gibbs support and caloric cycle using one drop and one upper liquidus bound."""

from certify_joint import J, D, iv, I, fusion, fusionH, csv, OUT, F
from itertools import product
from functools import lru_cache
from dropcontrast import lines


def box(a, b):
    return I([J(D(a)).a, J(D(b)).b])


def bound(u):
    return float(u.a), float(u.b)


def fmt(v):
    return tuple(round(u, 5) for u in bound(v))


@lru_cache(None)
def weights(Ta, Tb, AA):
    T = box(Ta, Tb)
    A = J(D(AA))
    U = box("1070.50", "1070.52")
    Z = I(852)
    j = T * (1 / A - 1 / U)
    d = 1 - T / U

    def e(l, h, v):
        return T * (iv.log(h / l) - (h - l) / v)

    def b(l, h):
        return T * ((h - l) / A - iv.log(h / l))

    return T, A, U, j, d, e(T, Z, U), e(T, A, A), e(Z, U, U), b(A, Z), b(Z, U)


def raw(b):
    # Maximal subtractions from molar transfer. 297.73 ± .15, 0 < Cp < 60.
    return (J(D("74.551")) - J(D("32.157")) * b) * J(D("1213.85")) - J(D(".57")) * 60


def formula(a, c, AA, e, b, ref="total", allow=0):
    T, A, U, j, d, E1, E2, E3, B1, B2 = weights(a, c, AA)
    p = b / e
    w = (1 - b) / (1 - e)
    k = p * d - w * (d - j)
    vlo = p * E1 - w * E2 + B1
    vhi = p * E3 + B2
    v = vlo + vhi
    if ref == "total":
        # Conservative integral of JANAF solid Cp above 298.15. Tabulated 600 K, Cp<=60 thereafter.
        h0 = raw(b) - (16270 - 555 * b + 60 * (T - 600) + 1) - allow
        rhs = j * h0
    else:
        # Nominal common-temperature drops including linear endpoint offsets.
        U = J(D("1070.51"))
        j = T * (1 / A - 1 / U)
        d = 1 - T / U
        k = p * d - w * (d - j)
        x, y = lines(-1)
        h0 = (
            J(x[1])
            + b * J(y[1])
            - (1 - b) * J(D("76631.54596"))
            - b * J(D("69905.07298"))
            - allow
        )
        F0 = (1 - e) * fusion(0, T) + e * fusion(1, T)
        F1 = fusion(1, A) * T / A

        def hs(s):
            from certify_basin import coeff

            a, _, c, d0, f = map(J, coeff[s])
            return a - c * T**2 - d0 * T + 2 * f / T

        rhs = j * h0 + (1 - w) * F1 - (p - w) * F0 + k * ((1 - e) * hs(0) + e * hs(1))
    assert k > 0 and vlo > 0 and vhi > 0
    target = J(D("13226.8792"))
    cp = J(D("74.916612")) if ref == "total" else I(0)
    return dict(
        C=(rhs - k * target) / v,
        upperC=(rhs - k * target - vlo * cp) / vhi,
        L0=rhs / k,
        L=(rhs - v * cp) / k,
        span=v / k,
        low_share=vlo / v,
        drop=h0,
        loss=(rhs - k * target - v * cp) / j,
    )


def envelope(e0, e1, b0, b1, t0, t1, A, ref, allow=0, steps=(12, 16, 4)):
    n, m, l = steps

    def cut(lo, hi, count):
        lo = D(lo)
        hi = D(hi)
        if lo == hi:
            return [(lo, hi)]
        return [
            (lo + (hi - lo) * i / count, lo + (hi - lo) * (i + 1) / count)
            for i in range(count)
        ]

    assert b1 <= 0.601 and e1 <= b0
    rows = [
        formula(a, c, A, box(e, f), box(b, g), ref, allow)
        for (a, c), (e, f), (b, g) in product(
            cut(t0, t1, n), cut(e0, e1, m), cut(b0, b1, l)
        )
    ]
    return dict(
        e0=e0,
        e1=e1,
        b0=b0,
        b1=b1,
        t0=t0,
        t1=t1,
        A=A,
        ref=ref,
        allow=allow,
        **{k: min(bound(v[k])[0] for v in rows) for k in rows[0]},
    )


def run():
    rows = []
    for ref in ["total", "excess"]:
        for e0, e1, b0, b1, t0, t1 in [
            (0.582, 0.582, 0.595, 0.595, 625.15, 625.15),
            (0.58, 0.59, 0.595, 0.595, 623.15, 628.15),
            (0.58, 0.59, 0.593, 0.597, 623.0, 630.0),
            (0.575, 0.59, 0.590, 0.600, 620.0, 630.0),
        ]:
            for A in [646.15, 654.15]:
                for allow in [0, 500]:
                    v = envelope(e0, e1, b0, b1, t0, t1, A, ref, allow)
                    rows.append(v)
                    if not allow:
                        print(
                            ref,
                            e0,
                            b0,
                            A,
                            *[round(v[q], 3) for q in ["C", "upperC", "L", "loss"]],
                        )
    with (OUT / "closure.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    run()
