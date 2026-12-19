"""Joint tests with correlated drop errors and a consistent temperature law."""

from coupled import (
    SOC,
    Field,
    np,
    pd,
    OUT,
    R,
    drive,
    P,
    r,
    splits,
    X,
    H,
    U,
    Pool,
    product,
)
from drops import mix, pure, janaf, ur, u, tr, B
from math import log
from certify_joint import fusionH

XE = 0.582
TE = 626.5


def path(t, low, high, breakpoint=852.0):
    # Two integrals int Cp dT and int Cp dlnT from tr to t, in J/mol and J/mol/K.
    z = max(t, breakpoint)
    h = high * (z - tr) + low * (t - z)
    s = high * log(z / tr) + low * log(t / z)
    return h, s


def cpterm(t, x, s, c, d):
    a, b = path(t, c, d)
    shape = 4.0 * ((1.0 - s) * x * x + s * (1 - x) ** 2)
    return shape * a / 1000, shape * (a / t - b) / R


def shared(o, h, kind, scale=1.0):
    delta = o.vec(2)
    if kind in ("shared", "fixed", "JANAF"):
        for j, v in enumerate(delta):
            if kind == "shared":
                o.ge(ur[j] * scale / 1000 + v)
                o.ge(ur[j] * scale / 1000 - v)
            else:
                o.equal(v)
    for i, x in enumerate(X):
        if kind == "none":
            break
        if kind == "quoted":
            m = h.value(x, x) * R - H[i] / 1000
            e = U[i] * scale / 1000
        else:
            y = (mix[i] - B[i] @ (janaf if kind == "JANAF" else pure)) / 1000
            m = h.value(x, x) * R - y + (1.0 - x) * delta[0] + x * delta[1]
            e = u[i] * scale / 1000
        o.ge(e + m)
        o.ge(e - m)
    return delta


def build(split, tol, kind, c, d, scale=1.0, more=(), regular=False):
    o = SOC()
    points = [*X, XE, *[v.x for v, s in split], *more]
    h = Field(o, points)
    g = Field(o, points)
    if regular:
        o.equal(h.L)
    delta = shared(o, h, kind, scale)
    for v, side in split:
        for s in (0, 1):
            for sg in [-1, 1]:
                if sg == -1 and side != s:
                    continue
                t = v.t + sg * tol
                value = (
                    drive(r, s, v.x, t, "ideal")
                    + h.value(v.x, s) * (1000 / t)
                    + g.value(v.x, s)
                    + cpterm(t, v.x, s, c, d)[1]
                )
                o.ge(-sg * value)
    obj = o.var()
    o.ge(obj - g.L)
    o.ge(obj - h.L)
    return o, h, g, obj, delta


def latent(h, t, x, c, d):
    return (
        R * h.value(x, x)
        + cpterm(t, x, x, c, d)[0]
        + ((1 - x) * fusionH(0, t) + x * fusionH(1, t)) / 1000
    )


def test(args):
    tol, kind, c, d, n, regular, scale = args
    split = next(z for z in splits(P, tol) if sum(1 - w for a, w in z) == n)
    o, h, g, L, delta = build(split, tol, kind, c, d, regular=regular, scale=scale)
    z = o.solve(L, 1.0e-9)
    base = dict(
        tol=tol, kind=kind, c=c, d=d, n=n, regular=regular, scale=scale, status=z.status
    )
    if not z.solved:
        return [base]
    m = latent(h, TE, XE, c, d)
    base.update(
        L=z.obj,
        latent=m.val(z.x),
        H=h.value(XE, XE).val(z.x) * R,
        Kshift=delta[0].val(z.x),
        Lshift=delta[1].val(z.x),
        hk=min(v.val(z.x) for v in h.k),
        sk=min(v.val(z.x) for v in g.k),
    )
    data = []
    for cap in (6.0, 12.0, 24.0):
        row = {**base, "cap": cap}
        if z.obj <= cap + 0.00001:
            a, l, b, j, e = build(split, tol, kind, c, d, regular=regular, scale=scale)
            f = latent(l, TE, XE, c, d)
            a.ge(cap - j)
            lo = a.solve(f)
            hi = a.solve(-f)
            assert lo.solved and hi.solved
            row.update(low=lo.obj, high=-hi.obj)
        data.append(row)
    return data


def jobs():
    for tol in [2.0, 5.0, 10.0]:
        for j, s in enumerate(splits(P, tol)):
            n = sum(1 - i for v, i in s)
            for c, d in [(i, i) for i in [0.0, 2.0, 4.0, 6.0, 8.0]] + [
                (3.0, t) for t in [6.0, 9.0, 12.0, 18.0, 24.0]
            ]:
                for kind in ["none", "quoted", "shared", "contrast", "fixed", "JANAF"]:
                    for reg in [False, True]:
                        if reg and kind not in ["contrast", "shared", "none"]:
                            continue
                        yield tol, kind, c, d, n, reg, 1.0
                if tol == 2.0:
                    for scale in [0.5, 1.25, 1.5, 2.0]:
                        for kind in ("quoted", "shared", "contrast"):
                            yield tol, kind, c, d, n, False, scale


def run():
    with Pool(4) as pool:
        df = pd.DataFrame([w for v in pool.map(test, jobs()) for w in v])
    df.to_csv(OUT / "heatlaw.csv", index=False)
    print(df.status.value_counts())
    print(
        df.query("tol==2 & n==8 & scale==1 & c==d & cap==12 & (~regular)")
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
