"""Select activity measurements by guaranteed separation at prescribed composition uncertainty."""

from local import parent, drive, pure, R, OUT, np, pd, lru_cache
from basinproof import P, r, weights
from unknown import rows
from moments import Liquid
from jointproof import S, joint, weights as both
import json
from itertools import product


def delta(x, t, k):
    # salt exchange relative to pure liquids, in RT units
    return (drive(r, 1, x, t, k) - pure(r, 1, t)) - (
        drive(r, 0, x, t, k) - pure(r, 0, t)
    )


def contrast(u, a, b):
    return u.value(b, 1) - u.value(b, 0) - u.value(a, 1) + u.value(a, 0)


def proof(a, b, t, kind, sg):
    def diff(k):
        return delta(b, t, k) - delta(a, t, k)

    if kind == "joint":
        o, h, g, v = joint(S[1], 2.0, 1.0, None, "balanced", more=(a, b))
        o.ge(12.0 - v)
        obj = contrast(h, a, b) * (1000 / t) + contrast(g, a, b)
        base = diff("ideal")
    else:
        con = rows(r, S[1], "cal", 2.0)
        o = Liquid([q.x for q in P] + [a, b], 24.0)
        o.apply(con)
        obj = contrast(o, a, b)
        base = diff("cal")
    z = o.solve(-sg * obj, 2.0e-10)
    if not z.solved:
        z = o.solve(-sg * obj, 1.0e-8)
    assert z.solved, z.status
    meta = [a, b, t, kind, sg]
    proof = (
        both(meta, o.multipliers, 8)
        if kind == "joint"
        else weights(meta, o.multipliers[1:], con)
    )
    return (base - sg * z.obj) * R * t / 96.485, proof


@lru_cache(None)
def value(x, t, k):
    return delta(x, t, k) * R * t / 96.485


def levels(a, b, dx, t, k):
    return [value(b + sg * dx, t, k) - value(a - sg * dx, t, k) for sg in (-1, 1)]


def search(t, dx, lo, hi):
    # optimize over both possible rankings. Lexicographic tie breaking.
    grid = np.round(np.arange(lo, hi + 0.0001, 0.001), 3)
    y = {
        k: np.array([[value(x + v * dx, t, k) for x in grid] for v in (-1, 1)])
        for k in ("sp", "mol")
    }
    best = (-np.inf, 0, 0, "")
    for k, h in [("sp", "mol"), ("mol", "sp")]:
        # min prediction of k minus max prediction of h
        a = y[h][0] - y[k][1]
        b = y[k][0] - y[h][1]
        i = 0
        for j in range(1, len(grid)):
            if a[j - 1] > a[i]:
                i = j - 1
            best = max(best, (a[i] + b[j], grid[i], grid[j], k))
    return best


def tests():
    # Arbitrary charge potential and reference changes. Same junction for both probes.
    rng = np.random.default_rng(617)
    err = []
    from scipy.integrate import quad

    for i in range(100):
        t = rng.uniform(900.0, 1100.0)
        a, b = sorted(rng.uniform(0.40, 0.95, 2))
        k = "sp" if i % 2 else "mol"
        q = R * t / 96.485
        phi = rng.normal() * 100
        # Separate freely chosen single-ion split.
        dc = rng.normal() * 100
        w = []
        for s in (1, 0):
            mu = q * (drive(r, s, b, t, k) - drive(r, s, a, t, k))
            w.append(mu - dc + phi)
            gas = -dc + phi
            assert abs(w[-1] - gas - mu) < 1.0e-9

        def cv(x):
            return 1 / (x * (1 - x)) + parent(r, k, x, t).hess / (R * t)

        def tau(x):
            return (1 - x) * (1 - 0.22 * x**2)

        v = quad(lambda x: tau(x) * cv(x), a, b)[0] * q
        u = quad(lambda x: -(1.0 - tau(x)) * cv(x), a, b)[0] * q
        z = value(b, t, k) - value(a, t, k)
        err.append(
            dict(
                test=i, diff=w[0] - w[1] - z, transport=v - u - z, Li=v, K=u, exchange=z
            )
        )
        assert abs(v - u - z) < 1.0e-8 and abs(w[0] - w[1] - z) < 1.0e-8
    pd.DataFrame(err).to_csv(OUT / "pair_controls.csv", index=False)


def run():
    tests()
    data = []
    certs = []
    for t, dx in product([913.15, 1070.51], [0.0, 0.0005, 0.001, 0.002, 0.005]):
        best = search(t, dx, 0.35, 0.95)
        opt = search(t, dx, 0.35, 0.90)
        for design, a, b in [
            ("preset", 0.582, 0.95),
            ("grid", best[1], best[2]),
            ("restricted", opt[1], opt[2]),
            ("center", 0.35, 0.582),
        ]:
            sol = {k: levels(a, b, dx, t, k) for k in ["sp", "mol"]}
            for k in ["basin", "joint"]:
                v = []
                for s in [-1, 1]:
                    aa = round(a - s * dx, 7)
                    bb = round(b + s * dx, 7)
                    z, p = proof(aa, bb, t, k, s)
                    v.append(z)
                    certs.append(p)
                sol[k] = v

            def gap(k, h):
                return max(sol[k][0] - sol[h][1], sol[h][0] - sol[k][1])

            w = gap("sp", "mol")
            if design in ["grid", "restricted"]:
                assert abs(w - (best if design == "grid" else opt)[0]) < 1.0e-8
            data.append(
                dict(
                    t=t,
                    dx=dx,
                    design=design,
                    a=a,
                    b=b,
                    sep=w,
                    tolerance=w / 2,
                    **{
                        k + "_" + s: g
                        for k, v in sol.items()
                        for s, g in zip(["lo", "hi"], v)
                    },
                    **{
                        k + "_" + h: gap(k, h)
                        for k, h in product(["sp", "mol"], ["basin", "joint"])
                    },
                )
            )
    df = pd.DataFrame(data)
    df.to_csv(OUT / "pair.csv", index=False)
    (OUT / "pair.json").write_text(json.dumps(certs))
    print(df.query("t==913.15").round(2).to_string(index=False))


if __name__ == "__main__":
    run()
