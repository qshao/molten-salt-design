"""Continuous rectangular assay/plot stress for the sodium 15→751 comparison."""

from itertools import permutations, product
import pandas as pd
from interval import (
    I,
    IR,
    sqrt,
    log,
    minus,
    dot,
    mv,
    down,
    up,
    thermal,
    coefficients,
    diff,
    feed,
    temp,
    OUT,
    N,
)
from functools import lru_cache


@lru_cache(None)
def differences(L, U):
    t = I(L)
    u = I(U)
    g, h = thermal(N, t)[0], thermal(N, u)[0]
    w = [
        minus([v / (IR * t) for v in a], [v / (IR * u) for v in b])
        for a, b in zip(g, h)
    ]
    return w, minus(diff(N, t), diff(N, u))


def raw(s, L, U):
    """Temperature change in the partial potentials. Cancel all entropic terms."""
    w, pure = differences(str(L), str(U))
    L = I(L)
    U = I(U)
    d, k, eta, _, _, _, A = coefficients(N)
    z = dot([s[j] * k[j] for j in range(3)], d) / dot(s, k)
    beta = (1 / L - 1 / U) / IR
    rad = [eta * k[i] * (d[i] - z) ** 2 / 2 for i in range(3)]
    a = mv(w, s)
    h = dot(s, a) / 2
    x2 = [v**2 for v in s]
    b = mv(A, s)
    r = mv(list(zip(*A)), x2)
    g = dot(x2, b)
    return [
        pure[i] + a[i] - h + beta * (rad[i] + 2 * s[i] * b[i] + r[i] - 2 * g)
        for i in range(3)
    ]


def assay(shift):
    if not shift:
        return [feed(15)]
    return [
        [v + I(k) * I(str(shift)) for v, k in zip(feed(15), signs)]
        for signs in permutations([-1, 0, 1])
    ]


def plotted(px, rounding=True):
    if px == 0 and not rounding:
        return [feed(751)]
    rows = []
    for sign, r in product([-1, 1], [".3815", ".3825"] if rounding else [".382"]):
        na = feed(751)[0] + sign * I(px) / I("460.5")
        c = (1 - na) / (1 + I(r))
        rows.append([na, I(r) * c, c])
    return rows


def hull(vals):
    return I([min(v.a for v in vals), max(v.b for v in vals)])


def box(rows):
    return [hull(r) for r in zip(*rows)]


def bounds(X, Y):
    x, y = box(X), box(Y)
    # Jointly convex squared Hellinger distance reaches its maximum at vertices.
    h = hull(
        [sum((sqrt(a) - sqrt(b)) ** 2 for a, b in zip(z, v)) / 2 for z in X for v in Y]
    )
    ans = []
    for a, b in zip(x, y):
        r = sqrt(a * b)
        e = I([0, h.b]) * (2 - 2 * r) / (2 * r)
        ans.append(log(b / a) / 2 + log(1 + e + sqrt(e * (2 + e))))
    return ans


def ratio(q, u):
    assert u.b > 0
    return down(q / u.b) if q.a > 0 else 0.0


def scenario(shift, px, band, exact=False, rounding=True):
    x = assay(shift)
    y = plotted(px, rounding)
    gains = bounds(x, y)
    t = "851.2" if exact else "861.2"
    I(10**18)
    # Shrink U outwards in the favorable direction to use a common low edge.
    u = I(int(down(temp(751) - 10 - I(px) * 500 / 408) * 10**10)) / 10**10
    # Use exact decimal lattice to form the cached low edge.
    u_str = f"{float(u.a) - 1e-9:.10f}"
    assert I(u_str) < temp(751) - 10 - I(px) * 500 / 408
    beta = (1 / I(t) - 1 / I(u_str)) / IR
    q = raw(box(x), t, u_str)
    trials = []
    for name, host, solute, H, cap in [
        ("N", 0, 0, 0, "0"),
        ("K", 1, 1, 0, "0"),
        ("C", 2, 2, 0, "0"),
        ("NK", 1, 0, 24770, ".05"),
        ("KC", 2, 1, 10448, ".25"),
    ]:
        v = I(cap)
        loss = (1 - v) * q[host] + v * q[solute] - (H * v + band) * beta
        lim = (1 - v) * gains[host] + v * gains[solute]
        trials.append((ratio(loss, lim), name, down(loss), up(lim)))
    val, phase, lo, hi = min(trials)
    return dict(
        assay=shift,
        pixels=px,
        band=band,
        exact=exact,
        rounding=rounding,
        L=t,
        U=u_str,
        minimum_peak=val,
        limiting=phase,
        loss_min=lo,
        gain_max=hi,
        **{f"M_{phase}": val for val, phase, _, _ in trials},
    )


def run():
    rows = [
        scenario(s, p, b, e, r)
        for s, p, b, e, r in product(
            [0, 0.0025, 0.005, 0.01],
            [0, 1, 2, 4],
            [0, 5000, 10000],
            [False, True],
            [False, True],
        )
    ]
    df = pd.DataFrame(rows)
    print(
        df.query("not exact and rounding and band==0").pivot(
            index="assay", columns="pixels", values="minimum_peak"
        )
    )
    print(
        df.query("not exact and rounding and pixels==2").pivot(
            index="assay", columns="band", values="minimum_peak"
        )
    )
    print(
        df.query("assay==0 and pixels==0 and not rounding and band==0").to_string(
            index=False
        )
    )
    df.to_csv(OUT / "stress.csv", index=False)


if __name__ == "__main__":
    run()
