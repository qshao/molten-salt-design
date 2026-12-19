"""Necessary and sufficient numerical tests with regular-solution terminal solids."""

from unknown import (
    splits,
    rows,
    contact,
    listing,
    Liquid,
    OUT,
    Pool,
    R,
    pd,
    np,
    drive,
    brentq,
    lru_cache,
)
from local import parent, fusion
from math import log, log1p, exp
from itertools import product
from basinproof import P, r


def psi(y, t, W):
    if y in (0.0, 1.0):
        return 0.0
    return y * log(y) + (1 - y) * log1p(-y) + W * y * (1 - y) / (R * t)


def best(d, t, W, cap=None):
    """Maximum y*d-psi(y) on one side. cap no larger than the local spinodal."""
    a = W / (R * t)
    if cap is None:
        if d > 0:
            g, y = best(-d, t, W)
            return d + g, 1 - y
        cap = 0.5 * (1 - np.sqrt(1 - 2 / a))
    assert cap < 0.5 and 2 * a * cap * (1 - cap) < 1 + 1.0e-10

    def f(y):
        return log(y) - log1p(-y) + a * (1 - 2 * y) - d

    if f(cap) <= 0:
        y = cap
    elif d - a < -100:
        y = 0.0
    else:
        y = brentq(f, exp(d - a - 2), cap, xtol=1.0e-21)
    return d * y - psi(y, t, W), y


@lru_cache(None)
def cap(t, W):
    return best(0.0, t, W)[1]


def terms(x, s, t, W, k="cal"):
    p = drive(r, s, x, t, k)
    d = drive(r, 1 - s, x, t, k) - p
    return p, d


def field_bounds(v, s, W, tol):
    # Change in the scaled field from any T in [B,U] to B.
    B = v.t - tol
    U = v.t + tol
    m = cap(U, W)
    # Every individual transfer enthalpy at these feeds lies in (0,28000).
    D = 28000.0 * (1 / B - 1 / U) / R
    y = parent(r, "cal", v.x, v.t).mu(v.x)
    for t in (B, U):
        for i in (0, 1):
            q = fusion("KL"[i], "Cl", t) + y[1 - i]
            assert 0.0 < q < 28000.0
    assert (v.x if not s else 1 - v.x) > m
    return D, m


def solve(split, W, tol, L=None, target=None, niter=4):
    o = Liquid([v.x for v, s in split] + ([] if target is None else [target[0]]), L=L)
    obj = (
        o.L
        if L is None
        else (-target[2] * o.value(*target[:2]) if target is not None else 0.0)
    )
    state = []
    for v, s in split:
        B = v.t - tol
        U = v.t + tol
        im = o.value(v.x, s)
        shift = o.value(v.x, 1 - s) - im
        ph, dh = terms(v.x, s, U, W)
        pl, dl = terms(v.x, s, B, W)
        hp = ph + im
        hd = dh + shift
        lp = pl + im
        ld = dl + shift
        D, m = field_bounds(v, s, W, tol)
        o.ge(D - ld)
        for y in [0.0, m, 1 - m, 1.0]:
            o.ge(psi(y, U, W) - hp - y * hd)
        o.ge(lp + best(D, B, W, m)[0])
        state.append((v, s, hp, hd, lp, ld, D, m))
    z = o.solve(obj)
    if not z.solved:
        return z, o, None
    # Add a necessary upper L for optimizations of the lower envelope.
    if L is None:
        o.ge(max(300.0, np.ceil(z.obj * 2.0 + 1)) - o.L)
    for it in range(niter):
        for v, s, hp, hd, lp, ld, D, m in state:
            B = v.t - tol
            U = v.t + tol
            # Add cuts at the previous solution and the trial field endpoints.
            current = hd.val(z.x)
            for t in (current,):
                _, y = best(t, U, W)
                o.ge(psi(y, U, W) - hp - y * hd)
            lo = o.solve(ld, tol=1e-8)
            hi = o.solve(-ld, tol=1e-8)
            if not lo.solved or not hi.solved:
                if "Infeasible" in lo.status or "Infeasible" in hi.status:
                    return o.solve(obj), o, None
                continue
            a = lo.obj - 1.0e-5
            b = min(D, -hi.obj + 1.0e-5)
            if a >= b:
                continue
            l = best(a, B, W, m)[0]
            u = best(b, B, W, m)[0]
            slope = (u - l) / (b - a)
            assert -1.0e-8 <= slope <= m + 1.0e-8
            o.ge(lp + l + slope * (ld - a))
        z = o.solve(obj)
        if not z.solved:
            return z, o, None
    return z, o, state


def check(y, state, W, tol):
    err = []
    feed = []
    for v, s, hp, hd, lp, ld, D, m in state:
        B = v.t - tol
        U = v.t + tol
        h, z = best(hd.val(y), U, W)
        a, b = best(ld.val(y), B, W, m)
        err.extend([h + hp.val(y), -a - lp.val(y)])
        feed.append((v.id, s, b, z, err[-2], err[-1]))
    return max(err), feed


def trace(job):
    W, tol, n = job
    split = next(split for split in splits(P, tol) if sum(1 - s for v, s in split) == n)
    z, o, state = solve(split, W, tol, niter=3)
    d = dict(W=W, tol=tol, split=n, status=z.status, L=z.obj)
    if not state:
        return d, []
    err, rec = check(z.x, state, W, tol)
    d["residual"] = err
    d["max_minority"] = max(
        max(min(u, 1 - u), min(v, 1 - v)) for i, s, u, v, h, l in rec
    )
    d["min_k"] = min(v.val(z.x) for v in o.k)
    return d, [
        dict(W=W, tol=tol, split=n, id=i, s=s, low=y, high=h, da=da, db=db)
        for i, s, y, h, da, db in rec
    ]


def run():
    work = [
        (W, t, sum(1 - s for v, s in split))
        for W, t in product([24700.0, 100000.0], [2.0, 5.0, 10.0])
        for split in splits(P, t)
    ]
    with Pool(4) as pool:
        out = pool.map(trace, work)
    A = pd.DataFrame([d for d, s in out])
    A.to_csv(OUT / "regular.csv", index=False)
    pd.DataFrame([v for d, s in out for v in s]).to_csv(
        OUT / "regular_fields.csv", index=False
    )
    print(A.round(6).to_string(index=False))


if __name__ == "__main__":
    run()
