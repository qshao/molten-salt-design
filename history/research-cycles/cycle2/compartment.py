"""Support functions for a temperature-dependent nonnegative cluster block.

At xA and xB the energies are arbitrary, subject only to a cap and ratio.
The constraints on the ratio allow different temperature laws for every
population. Degree elevation includes lower orders for the same cap.
"""

import numpy as np
from scipy.optimize import minimize_scalar, brentq
from context41 import DATA, states, R, OUT, save, fmt
from surfaces import variants
from shell_limits import point, BASES
from verify_branch import CUT


def targets():
    for i, k in enumerate("NKC"):
        yield k, np.eye(3)[i], 0.0
    for k, (i, j, p, c) in CUT.items():
        yield k, float(c) * np.eye(3)[i] + (1.0 - float(c)) * np.eye(3)[j], float(c) * p


def gap(name, x1, x2, t1, t2, share=6):
    m = variants()[name]

    def drive(x, t):
        act = states("NKC", "F", m("NKC", "F", x, t), t)
        return np.array([act[k][0] for k in "NKC"]) / (R * t)

    g = drive(x1, t1) - drive(x2, t2)
    return np.array(
        [share * (g @ y - P / R * (1 / t1 - 1 / t2)) for _, y, P in targets()]
    )


def design(n, x1, x2, t1, t2, cap, H):
    d1, p = point(x1, n)
    d2, r = point(x2, n)
    m = np.exp(-H / R * abs(1 / t1 - 1 / t2))
    P = np.array([p, p, p * m]) * cap
    Q = np.array([r * m, r, r]) * cap

    def bounds(q, side):
        return 1 - q + side * np.maximum(0, (side * (P - q * Q)).max(0)).sum()

    low = brentq(bounds, 0, 1 + cap, args=(-1,)) - 1.0e-8
    high = brentq(bounds, 0, 1 + cap, args=(1,)) + 1.0e-8
    assert 0 < low <= 1 <= high
    return P, Q, d1, d2, low, high


def max_affine(b, c):
    """Maximize a piecewise linear-fractional expression via Dinkelbach."""
    v = np.zeros(len(b))
    for i in range(24):
        arg = b - v[:, None, None] * c[None, :, :]
        ii = arg.argmax(1)
        rr = np.arange(arg.shape[2])[None, :]
        zz = np.arange(len(v))[:, None]
        positive = arg[zz, ii, rr] > 0
        num = (positive * b[zz, ii, rr]).sum(1)
        den = 1 + (positive * c[ii, rr]).sum(1)
        nextv = num / den
        if np.max(abs(v - nextv)) < 1.0e-12:
            return nextv
        v = nextv
    raise ValueError("envelope iteration")


def witness(P, Q, d1, d2, y, lo, hi):
    t = (lo + hi) * 0.5
    q = np.array([lo, hi])
    u = np.log(t) + (q - t) / t
    a = P * (d1 @ y)
    b = Q * (d2 @ y)

    def worst(c):
        const = c * (1 - q)
        arr = a + c * P - q[:, None, None] * (b + c * Q) - const[:, None, None] * P
        return max(u + const + max_affine(arr, P))

    sol = minimize_scalar(
        worst, method="bounded", bounds=(-100.0, 100.0), options={"xatol": 1e-7}
    )
    return sol.fun + 1.0e-8, sol.x


def bound(n, cap, H, t1, t2, x1, x2, count=6):
    P, Q, d1, d2, lo, hi = design(n, x1, x2, t1, t2, cap, H)
    cuts = np.linspace(lo, hi, count + 1)
    rows = []
    bounds = []
    for k, y, _ in targets():
        ks = []
        for a, b in zip(cuts, cuts[1:]):
            u, c = witness(P, Q, d1, d2, y, a, b)
            ks.append(u)
            rows.append(
                dict(n=n, cap=cap, H=H, t1=t1, t2=t2, phase=k, lo=a, hi=b, bound=u, c=c)
            )
        bounds.append(max(ks))
    return np.array(bounds), rows


def test(n, cap, H, i=15, j=751, delta=10.0, count=6):
    t1 = DATA[i].t + delta
    t2 = DATA[j].t - delta
    x1 = np.array(DATA[i].x)
    x2 = np.array(DATA[j].x)
    ub, weights = bound(n, cap, H, t1, t2, x1, x2, count)
    results = []
    for name in BASES:
        required = gap(name, x1, x2, t1, t2)
        low = required - ub
        results.append(
            dict(
                n=n,
                cap=cap,
                H=H,
                left=i,
                right=j,
                delta=delta,
                model=name,
                T1=t1,
                T2=t2,
                required=fmt(required),
                ceiling=fmt(ub),
                slack=fmt(low),
                weakest=list(targets())[low.argmin()][0],
                margin=low.min(),
                energy=low.min() * R * t2 / 6,
                exclude=int(low.min() > 1e-6),
            )
        )
    return results, weights


def run():
    rows = []
    proof = []
    for n, cap, enths in [
        (6, 6, [0, 25000, 50000, 75000]),
        (12, 6, [0, 10000, 20000, 25000, 40000]),
        (18, 6, [0, 5000, 10000, 15000, 20000]),
        (24, 6, [0, 2000, 5000, 7500, 10000, 15000]),
        (30, 6, [0, 2000, 5000]),
        (36, 6, [0]),
        (42, 6, [0]),
        (48, 6, [0]),
        (24, 1, [0, 10000, 25000, 50000]),
        (24, 0.125, [0, 25000, 50000, 100000]),
    ]:
        for H in enths:
            r, w = test(n, cap, H)
            rows += r
            proof += w
            print(n, cap, H, *(round(a["energy"]) for a in r), flush=True)
    save(OUT / "shell_joint.csv", rows)
    save(OUT / "shell_joint_proof.csv", proof)


if __name__ == "__main__":
    run()
