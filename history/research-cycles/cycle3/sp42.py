"""Lower bound on SP metric on the whole LNC triangle at high temperature."""

from mpmath import iv
from context42 import R, OUT, save
from boxes42 import exact as I, down
from verify42 import parameters, evaljet


def test(x, t, f):
    pars = parameters(t, "SP")
    rt = I(R) * t

    def dd(a, b):
        v = evaljet(x, [I(a), I(b), I(-a - b)], t, "SP", pars, False)
        return v.h / rt

    a, c, u = dd(1, 0), dd(0, 1), dd(1, -1)
    b = (a + c - u) / 2
    # H + (1-f) M, multiplied by det(M)^(-1) = x0 x1 x2.
    # First two Newton sums test positive definiteness in ideal metric.
    tr = x[0] * x[2] * a + x[1] * x[2] * c + x[0] * x[1] * u
    det = x[0] * x[1] * x[2] * (a * c - b * b)
    return 2 * (1 - f) + tr, (1 - f) ** 2 + (1 - f) * tr + det


def check(f):
    from fractions import Fraction as F

    t = iv.mpf([980, 1042])
    accepted = []
    todo = [(F(0), F(0), F(1))]
    while todo:
        a, b, w = todo.pop()
        if a + b >= 1:
            continue
        x = [I(u) + I(w) * iv.mpf([0, 1]) for u in (a, b)]
        c = max(0, 1 - (a + b + 2 * w))
        x.append(I(c) + I(1 - a - b - c) * iv.mpf([0, 1]))
        tr, det = test(x, t, I(f))
        if tr > 0 and det > 0:
            accepted.append(
                dict(
                    a=float(a),
                    b=float(b),
                    side=float(w),
                    factor=f,
                    trace=down(tr),
                    det=down(det),
                )
            )
        elif w > F(1, 512):
            todo.extend(
                (a + i * w / 2, b + j * w / 2, w / 2) for i in [0, 1] for j in [0, 1]
            )
        else:
            raise AssertionError((a, b, w, tr, det))
    assert (
        sum(
            r["side"] ** 2 * (0.5 if r["a"] + r["b"] + r["side"] == 1 else 1)
            for r in accepted
        )
        == 0.5
    )
    save(OUT / "sp42.csv", accepted)
    print(
        len(accepted),
        min(z["trace"] for z in accepted),
        min(z["det"] for z in accepted),
    )


if __name__ == "__main__":
    check("0.2")
