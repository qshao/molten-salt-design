"""Size implications conditional on an activity interpretation of the EMF."""

from local import contact, pure, OUT, R, np, pd, Pool
from solute import Test, limit, counts, inequalities, linprog
from itertools import product

r = contact(7)
U = 913.15
F = 96485.0
kV = R * U * 1000 / F


def make(voltage=1.74, mob=1.0, offset=0.0, dx=0.0, bound=0.0, dt=2.0):
    a = 841.15 + dt
    d = (voltage + offset) / (mob * kV)
    t = pure(r, 1, a) - bound * (1 / a - 1 / U) / R
    return Test(0.05 - dx, 0.10 + dx, d, t - d)


def necessary(test, equal):
    if test.delta <= 0:
        return 1
    for n in range(1, 101):
        q = limit(n, **test.__dict__)
        if q["uniform"] <= 0 if equal else not q["excluded"]:
            return n
    raise RuntimeError


def reduced(n, q, l, h, eq=False):
    # test P and P' simultaneously by allowing either endpoint ratio at each count.
    # at an intermediate u the columns are convex combinations of those extremes.
    m, k = counts(n, eq)
    A = []
    for v in [l, h]:
        y = k * v - m * q.delta
        a = np.exp(-np.maximum(y, 0))
        b = np.exp(np.minimum(y, 0))
        A.append(
            np.array(
                [
                    a * (np.where(k == 0, np.exp(m * q.d), 0.0) - 1),
                    a - b,
                    a * (q.z * m - k),
                    b * (k - q.w * m),
                ]
            )
        )
    return np.hstack(A)


def test(n, q, l, h, eq=False):
    A = reduced(n, q, l, h, eq)
    d = np.max(abs(A), axis=1)
    M = A / d[:, None]
    y = linprog(
        [0, 0, 0, 0, -1],
        A_ub=np.column_stack([-M.T, np.ones(M.shape[1])]),
        b_ub=np.zeros(M.shape[1]),
        bounds=[(-1.0, 1.0), (-1.0, 1.0), (0.0, 1.0), (0.0, 1.0), (None, None)],
        options=dict(
            dual_feasibility_tolerance=1.0e-9, primal_feasibility_tolerance=1.0e-9
        ),
    )
    assert y.success
    w = y.x[:-1] / d
    return min(w @ A), w


def cover(n, q, eq=False):
    a = q.delta / q.w
    b = q.delta / q.z
    assert a > 0
    stack = [""]
    proof = []
    while stack:
        path = stack.pop()
        i = int("0" + path, 2)
        u = a + (b - a) * i / (2 ** len(path))
        v = a + (b - a) * (i + 1) / (2 ** len(path))
        gap, w = test(n, q, u, v, eq)
        if gap > 1.0e-9:
            proof.append([path, w])
            continue
        t = (u + v) * 0.5
        g, _ = test(n, q, t, t, eq)
        if g <= 1.0e-9 or len(path) > 20:
            return None, t
        stack.extend([path + "1", path + "0"])
    return proof, None


def positive(n, q, u, eq):
    A = reduced(n, q, u, u, eq)
    m, k = counts(n, eq)
    L = len(m)
    a = linprog(
        np.r_[np.zeros(L), -1.0],
        A_eq=np.c_[np.vstack([np.ones(L), A[:, :L]]), np.r_[L, A[:, :L].sum(axis=1)]],
        b_eq=[1.0, 0, 0, 0, 0],
        bounds=(0, None),
        options=dict(
            primal_feasibility_tolerance=1.0e-10, dual_feasibility_tolerance=1.0e-10
        ),
    )
    if not a.success or a.fun >= -1.0e-10:
        return
    basis = list(map(int, np.where(a.x[:-1] > 1.0e-10)[0]))
    if len(basis) != 4:
        return
    return dict(size=n, eq=eq, u=float(u), basis=basis)


def generate(args):
    factor, off, dx, heat, dt = args
    q = make(mob=factor, offset=off, dx=dx, bound=heat, dt=dt)
    both = {}
    for eq in [False, True]:
        i = necessary(q, eq)
        low = i if not eq else both["mixed"]["excluded"] + 1
        for n in range(low, 72):
            proof, t = cover(n, q, eq)
            if t:
                break
        assert t
        if not eq:
            proofs = {n - 1: cover(n - 1, q, eq)[0]} if n > 1 else {}
        else:
            proofs = {j: cover(j, q, eq)[0] for j in range(low, n)}
        witness = None
        if n >= 2:
            for u in [
                t,
                *np.linspace(t - 0.006, t + 0.006, 401),
                *np.linspace(q.delta / q.w, q.delta / q.z, 100),
            ]:
                witness = positive(n, q, u, eq)
                if witness:
                    break
        both["equal" if eq else "mixed"] = dict(
            excluded=n - 1, simple=i - 1, proofs=proofs, witness=witness
        )
    return dict(factor=factor, offset=off, dx=dx, heat=heat, dt=dt, **both)


def cases():
    for factor, off, dx, H, dt in [
        (1.0, 0.0, 0.0, 0.0, 2.0),
        (0.9, 0.0, 0.0, 0.0, 2.0),
        (0.8, 0.07, 0.0, 0.0, 2.0),
        (0.8, 0.07, 0.005, 0.0, 2.0),
        (0.8, 0.07, 0.005, 2000.0, 2.0),
        (0.8, 0.07, 0.005, 5000.0, 2.0),
        (1.0, 0.0, 0.0, 250.0, 2.0),
        (1.0, 0.0, 0.0, 500.0, 2.0),
        (0.8, 0.07, 0.0, 250.0, 2.0),
        (1.0, 0.0, 0.0, 2000.0, 2.0),
        (1.0, 0.0, 0.0, 5000.0, 2.0),
        (1.0, 0.0, 0.0, 0.0, 10.0),
        (1.0, 0.07, 0.0, 0.0, 2.0),
        (0.8, 0.5, 0.005, 2000.0, 2.0),
        (0.8, 1.0, 0.005, 2000.0, 2.0),
    ]:
        yield factor, off, dx, H, dt


def run():
    import json

    with Pool(4) as pool:
        ans = pool.map(generate, cases())
    for i, v in enumerate(ans):
        print(
            i,
            [
                (v[k]["excluded"], v[k]["witness"] is not None)
                for k in ["mixed", "equal"]
            ],
        )
    (OUT / "emfsize.json").write_text(
        json.dumps(ans, default=lambda a: a.tolist(), indent=1)
    )


if __name__ == "__main__":
    run()
