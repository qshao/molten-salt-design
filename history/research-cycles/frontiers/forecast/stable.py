"""Convexity and bounded relative curvature with two temperature classes."""

from heatlaw import (
    SOC,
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
    shared,
    latent,
    tr,
    cpterm,
)
from local import pure
from moments import Cones
from math import log
from certify_joint import fusionH


def phi(y):
    return y * log(y) if y else 0.0


def KL(u, v):
    return phi(u) + phi(1 - u) - u * log(v) - (1 - u) * log(1 - v)


class Partial:
    def __init__(self, o, nodes):
        self.pts = {x: o.vec(2) for x in nodes}

    def value(self, x, s):
        if x in (0.0, 1.0):
            assert x == s
            return 0.0
        a, b = self.pts[x]
        return (1.0 - s) * a + s * b


def compare(o, x, y, p, q, scale):
    # lower convex and bounded by scaled ideal. Includes pure end convention.
    if x > 0.0 and x < 1.0:
        o.ge((q[0] - p[0]) * (1 - y) + (q[1] - p[1]) * y)
    if y > 0.0 and y < 1.0:
        o.ge((p[0] - q[0]) * (1 - x) + (p[1] - q[1]) * x)
    if scale is None:
        return
    if x == 0.0:
        o.ge(scale * KL(0.0, y) + q[0])
    elif y == 1.0:
        o.ge(scale * KL(1.0, x) + p[1])
    else:
        # relative smoothness via exponential measure
        o.logsum([b - a for a, b in zip(p, q)], scale, [1 - x, x])
        o.logsum([a - b for a, b in zip(p, q)], scale, [1 - y, y])


def build(
    xE,
    tE,
    tol,
    kind,
    phase=True,
    cap=False,
    delta=1.0,
    target=None,
    domain=(600.0, 1100.0),
    extra=None,
):
    nodes = sorted(set([xE, *X, *[v.x for v in P]]))
    o = Cones()
    h = Partial(o, nodes)
    g = Partial(o, nodes)
    shifts = shared(o, h, kind, delta)
    if extra is not None:
        for x in nodes:
            for s in [0, 1]:
                o.ge(fusionH(s, domain[0]) / 1000 + R * h.value(x, s) - extra)
    if phase:
        for v in P:
            for s in (0, 1):
                for sg in (-1, 1):
                    if sg == -1 and s != int(v.x > xE):
                        continue
                    T = v.t + sg * tol
                    d = pure(r, s, T) + h.value(v.x, s) * (1000 / T) + g.value(v.x, s)
                    o.ge(-sg * d)
    for s in (0, 1):
        o.equal(pure(r, s, tE) + h.value(xE, s) * (1000 / tE) + g.value(xE, s))
    scale = o.var() if cap else None
    if cap:
        o.ge(scale)
    for T in domain:
        y = [0.0, *nodes, 1.0]
        p = [
            [g.value(x, s) + (1000 / T) * h.value(x, s) for s in (0, 1)]
            if x in nodes
            else [0.0, 0.0]
            for x in y
        ]
        for a, b, u, v in zip(y, y[1:], p, p[1:]):
            compare(o, a, b, u, v, scale)
    heat = latent(h, tE, xE, 0, 0)
    if target is not None:
        lo, hi = target
        o.ge(hi - heat)
        o.ge(heat - lo)
    return o, h, g, shifts, scale, heat


def test(args):
    x, t, tol, kind, phase, target, extra = args
    o, h, g, w, z, v = build(
        x,
        t,
        tol,
        kind,
        phase,
        cap=target != "range",
        extra=extra,
        target=(0.99 * 3.13 * 4.184, 1.01 * 3.13 * 4.184) if target == "NIST" else None,
    )
    d = dict(x=x, T=t, tol=tol, kind=kind, phase=phase, target=target, extra=extra)
    if z is None:
        a = o.solve(v)
        b = o.solve(-v)
        d.update(
            status=a.status,
            statusHi=b.status,
            low=a.obj if a.solved else None,
            high=-b.obj if b.solved else None,
        )
    else:
        a = o.solve(z, 1e-8)
        d.update(status=a.status)
        if a.solved:
            d.update(
                M=a.obj,
                latent=v.val(a.x),
                K=w[0].val(a.x),
                Li=w[1].val(a.x),
                res=a.primal_residual,
            )
    return d


def jobs():
    for x, t in product(
        [0.581, 0.582, 0.583, 0.585], [623.15, 625.15, 626.5, 628.15, 630.0]
    ):
        for kind in ["quoted", "shared", "contrast", "none"]:
            for tol in (2.0, 10.0):
                for target in ["range", "free", "NIST"]:
                    for extra in (None, 0.0):
                        yield x, t, tol, kind, True, target, extra


def run():
    with Pool(4) as pool:
        a = pd.DataFrame(pool.map(test, jobs()))
    a.to_csv(OUT / "stable.csv", index=False)
    print(a.status.value_counts())
    print(a.query("x==.582 & tol==2 & T==625.15").round(3).to_string(index=False))


if __name__ == "__main__":
    run()
