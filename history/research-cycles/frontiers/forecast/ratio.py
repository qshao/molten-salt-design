"""A neutral salt activity ratio at two temperatures as a differential calorimeter."""

from pair import delta, levels, R, OUT, np, pd, parent, r
from dropcontrast import X, T, D, F, value
from certify_basin import area
from scipy.optimize import minimize, brentq
from scipy.integrate import quad
from itertools import product
from math import log
from functools import lru_cache

U = float(T[1])
a, b, c = map(float, X)


def loss(u):
    lo, hi = u
    if hi <= lo:
        return 1.0e6

    def dif(x):
        if x < a:
            p = 0
        elif x < b:
            p = (x - a) ** 2 / ((b - a) * (c - a))
        elif x < c:
            p = 1 - (c - x) ** 2 / ((c - b) * (c - a))
        else:
            p = 1.0
        return abs(p - np.clip((x - lo) / (hi - lo), 0, 1))

    # CDF difference is quadratic on each piece. Break at all roots.
    pts = np.unique([a, b, c, lo, hi])
    val = 0.0
    for x, y in zip(pts[:-1], pts[1:]):

        def coeff(t):
            u = x + t * (y - x)
            v = (u - lo) / (hi - lo)
            q = np.clip(v, 0.0, 1.0)
            if u < a:
                return -q
            if u < b:
                return (u - a) ** 2 / ((b - a) * (c - a)) - q
            if u < c:
                return 1 - (c - u) ** 2 / ((c - b) * (c - a)) - q
            return 1 - q

        A = coeff(0.0)
        BB = coeff(1.0)
        m = coeff(0.5)
        H = 2 * (A + BB - 2 * m)
        V = BB - H - A
        roots = np.roots([H, V, A])
        cuts = np.r_[
            0.0, np.sort([v.real for v in roots if v.imag == 0 and 0 < v.real < 1]), 1.0
        ]
        p = A * cuts + V * cuts**2 / 2 + H * cuts**3 / 3
        val += np.sum(abs(np.diff(p))) * (y - x)
    return val


def rational(lo, hi):
    x = [*X, lo, hi]

    def f(u):
        a, b, c = X
        if u <= a:
            p = F(0)
        elif u <= b:
            p = (u - a) ** 2 / ((b - a) * (c - a))
        elif u <= c:
            p = 1 - (c - u) ** 2 / ((c - b) * (c - a))
        else:
            p = F(1)
        return p - np.clip((u - lo) / (hi - lo), F(0), F(1))

    y = sorted(x)
    return sum(area(u, v, f(u), f((u + v) / 2), f(v)) for u, v in zip(y, y[1:]))


def wt(x, y, z):
    return (y - (c - b) * x / (c - a) - (b - a) * z / (c - a)) / ((b - a) * (c - b))


def chord(k, t):
    return wt(*(parent(r, k, x, t).enthalpy for x in [a, b, c]))


def mean(t, s):
    return log(s / t) / (1 / t - 1 / s)


def spread(t, s):
    assert t < U < s
    return (U / t - 1 - log(U / t) + log(s / U) - 1 + U / s) / (1 / t - 1 / s)


def match(t):
    return brentq(lambda s: mean(t, s) - U, U, 1800.0)


@lru_cache(None)
def e(x, t, k):
    from local import drive, pure

    return np.array([drive(r, i, x, t, k) - pure(r, i, t) for i in (0, 1)])


def direct(k, t):
    return wt(*(R * t * (e(x, t, k) @ np.array([1 - x, x])) for x in (a, b, c)))


def energy(x, k, t):
    return parent(r, k, x, t).enthalpy


def contrast_heat(k, t, u, v):
    def slope(x):
        # symmetric fourth-order evaluation, check against Gibbs thermal integration
        h = 1.0e-4

        def y(d):
            return energy(x + d * h, k, t)

        return (8 * (y(1) - y(-1)) - y(2) + y(-2)) / (12 * h)

    return (slope(u) - slope(v)) / (2 * (v - u))


def design(lo, hi, t, s, k):
    p, q = levels(lo, hi, 0.0, t, k)[0], levels(lo, hi, 0.0, s, k)[0]
    A = 96.485 / (2 * (hi - lo))
    z = -A * (s * p - t * q) / (s - t)
    ref = quad(lambda v: contrast_heat(k, v, lo, hi) / v**2, t, s, epsabs=1.0e-9)[0] / (
        1 / t - 1 / s
    )
    assert abs(z - ref) < 0.001, (k, z, ref)
    trop = (s * direct(k, t) - t * direct(k, s)) / (s - t)
    test = quad(lambda v: chord(k, v) / v**2, t, s)[0] / (1 / t - 1 / s)
    assert abs(trop - test) < 0.001, (trop, test)
    v0 = chord(k, U)
    c0 = contrast_heat(k, U, lo, hi)
    return dict(
        low=p,
        high=q,
        average=z,
        center=c0,
        thermal=z - c0,
        space=c0 - v0,
        triangle=v0,
        tri_avg=trop,
        check=z - ref,
        check_tri=trop - test,
    )


def quad_obs(k, t, N):
    def midpoint(u, v):
        p = np.linspace(u, v, N + 1)
        x = (p[:-1] + p[1:]) / 2
        y = [delta(w, t, k) - log(w / (1 - w)) for w in x]
        return R * t * np.mean(y)

    return (midpoint(a, b) - midpoint(b, c)) / (c - a)


def run():
    sol = minimize(
        loss,
        [0.38, 0.69],
        method="Nelder-Mead",
        options=dict(xatol=1.0e-11, fatol=1.0e-13),
    )
    assert sol.success
    print(sol.x, sol.fun)
    pairs = [
        ("midpoints", float((X[0] + X[1]) / 2), float((X[1] + X[2]) / 2)),
        ("rounded", 0.372, 0.700),
        ("four", 0.400, 0.575),
    ]
    temperatures = [
        (980.0, 1300.0),
        (1000.0, 1200.0),
        (980.0, match(980.0)),
        (965.0, match(965.0)),
    ]
    rows = []
    scores = []
    quadrows = []
    for (name, u, v), (t, s) in product(pairs, temperatures):
        a0, b0 = map(D, (u, v))
        dist = rational(a0, b0)
        assert abs(float(dist) - loss([u, v])) < 1.0e-11
        mol = design(u, v, t, s, "mol")
        sp = design(u, v, t, s, "sp")
        sen = 96.485 * (s + t) / (2 * (v - u) * (s - t))
        for k, y in [("mol", mol), ("sp", sp)]:
            rows.append(
                dict(
                    name=name,
                    u=u,
                    v=v,
                    t=t,
                    s=s,
                    model=k,
                    W1=float(dist),
                    weight_center=mean(t, s),
                    alpha=sen,
                    spread=spread(t, s),
                    **y,
                )
            )
        for dx in [0.0, 0.0005, 0.001, 0.002, 0.005]:
            # Fixed specimens at both temperatures. Compare all endpoint assignments.
            def box(k):
                z = []
                for p, q in product([-dx, dx], repeat=2):
                    signals = [levels(u + p, v + q, 0.0, T, k)[0] for T in (t, s)]
                    w = (
                        -96.485
                        * (s * signals[0] - t * signals[1])
                        / (2 * (v - u) * (s - t))
                    )
                    z.append(w)
                return min(z), max(z)

            l, h = box("mol")
            g, j = box("sp")
            scores.append(
                dict(
                    name=name,
                    t=t,
                    s=s,
                    dx=dx,
                    diff=mol["average"] - sp["average"],
                    tol_exact=abs(mol["average"] - sp["average"]) / (2 * sen),
                    mol_min=l,
                    mol_max=h,
                    sp_min=g,
                    sp_max=j,
                    tol_corners=max(l - j, g - h) / (2 * sen),
                )
            )
    for n in [1, 2, 4, 8, 16]:
        K = 100000.0
        err = K * ((b - a) ** 2 + (c - b) ** 2) / (24 * n * n * (c - a))
        for (t, s), k in product(temperatures, ("mol", "sp")):
            m = (s * quad_obs(k, t, n) - t * quad_obs(k, s, n)) / (s - t)
            y = (s * direct(k, t) - t * direct(k, s)) / (s - t)
            assert abs(m - y) < err
            quadrows.append(
                dict(n=n, model=k, t=t, s=s, result=m, true=y, error=m - y, bound=err)
            )
    A = pd.DataFrame(rows)
    A.to_csv(OUT / "ratio.csv", index=False)
    pd.DataFrame(scores).to_csv(OUT / "ratio_scores.csv", index=False)
    pd.DataFrame(quadrows).to_csv(OUT / "ratio_quad.csv", index=False)
    print(A.query("name=='rounded'").round(4).to_string(index=False))
    print(
        pd.DataFrame(scores)
        .query("name=='rounded' and t==980.")
        .round(4)
        .to_string(index=False)
    )


def uncertainty():
    # True mean temperature U by choice of s, second derivative scaled through Cp'.
    from math import exp

    u, v = 0.372, 0.700
    dist = float(rational(D(u), D(v)))
    out = []
    for t in [965.0, 980.0, 1000.0, 1020.0]:
        s = match(t)
        var = t * s - U * U
        assert var > 0.0
        A = 96.485 * (s + t) / (2 * (v - u) * (s - t))
        for k in ["mol", "sp"]:
            y = design(u, v, t, s, k)
            float(value(F(0), -1)) - y["average"]
            for K, H, dx in product(
                [50000.0, 100000.0, 200000.0],
                [0.0, 0.25, 1.0],
                [0.0, 0.0005, 0.001, 0.005],
            ):
                W = float(value(D(dx), -1))
                error = K * (dist + dx) / 2 + H * var / 2
                E = W - y["average"] - error
                out.append(
                    dict(
                        t=t,
                        s=s,
                        k=k,
                        D=dist,
                        variance=var,
                        measure=y["average"],
                        alpha=A,
                        dx=dx,
                        K=K,
                        H2=H,
                        raw=W,
                        error=error,
                        margin=E,
                        tolerance=E / A,
                        logtol=E / A * 96.485 / (R * s),
                        ratio=exp((E / A * 96.485 / (R * s))) - 1,
                    )
                )
    df = pd.DataFrame(out)
    df.to_csv(OUT / "ratio_uncertainty.csv", index=False)
    print(df.query("t==980 and K==100000 and H2==.25").round(5).to_string(index=False))


if __name__ == "__main__":
    run()
    uncertainty()
