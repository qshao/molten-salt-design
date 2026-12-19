"""Independent lever tests and stationary two-solid minima on Rb diagrams."""

import numpy as np
from scipy.optimize import brentq, root
from scipy.special import softmax
from rubidium36 import drives, raw, fusion, assessment
from solids36 import HENRY, STANDARD
from ladder35 import R, save, read
from arrests36 import DATA, TESTS, upper
from multi36 import pixels
from events36 import TAGS, tie, solids
from rubidium36 import FUSION


def available(s, a, mu, t):
    # Re-evaluate all projections of each equilibrium solid onto formula units.
    vals = drives(s, a, mu, t)
    Y = {k: [] for k in vals}
    for j in range(len(s)):
        z = np.roll(mu, -j)
        frac = {}
        v = drives(s[j:] + s[:j], a, z, t, fractions=frac)
        for k in vals:
            assert abs(v[k] - vals[k]) < 1e-6
            Y[k].append(frac[k])
    return vals, {k: np.array(v) for k, v in Y.items()}


def solve(law, i, tags, x0=None):
    q = DATA[i]
    s, a = q.s, q.a
    names = tags.split()

    def state(z):
        x = softmax(np.r_[z[:-1], 0.0])
        t = z[-1] * 1000
        if min(x) < 1e-7 or not 350 < t < 1550:
            return None
        v, Y = available(s, a, law(s, a, x, t), t)
        return x, t, v, np.stack([Y[k] for k in names])

    def func(z):
        pair = state(z)
        if pair is None:
            return 1.0e6 * (z - init)
        x, t, v, Y = pair
        f = [v[k] for k in names]
        if len(names) == 2:
            f.append(1.0e4 * np.linalg.det(np.vstack([Y, x])))
        return np.array(f)

    b = np.asarray(q.x)
    if x0 is None:
        x0 = b
    init = np.r_[np.log(x0[:-1] / x0[-1]), q.t * 0.001]
    ans = root(func, init, tol=1.0e-10)
    if state(ans.x) is None or np.max(abs(func(ans.x))) > 1.0e-5:
        return ["unresolved", *([np.nan] * 12)]
    x, t, v, Y = state(ans.x)
    assert np.max(abs(Y.sum(1) - 1)) < 1.0e-10
    w = np.linalg.lstsq(Y.T, x, rcond=None)[0]
    assert max(abs(Y.T @ w - x)) < 1.0e-6
    extra = max(u for k, u in v.items() if k not in names)
    kind = "eutectic" if len(names) == 3 else "stationary"
    if min(w) < 0:
        kind = "peritectic" if len(names) == 3 else "outside"
    feed = np.linalg.solve(Y.T, b) if len(names) == 3 else np.full(3, np.nan)
    feasible = w.min() > 0 and extra < 1.0e-4
    steps = []
    if feasible:
        # Probe along 24 directions. A stationary point need not be a local minimum.
        for angle in np.linspace(0, np.pi * 2, 24, endpoint=False):
            u, v = np.cos(angle), np.sin(angle)
            y = x + min(1.0e-3, 0.25 * x.min()) * np.array([u, v, -u - v])
            steps.append(
                brentq(
                    lambda v: max(drives(s, a, law(s, a, y, v), v).values()),
                    max(260.0, t - 30.0),
                    t + 30.0,
                )
                - t
            )

    def txt(v):
        return "/".join(map(str, v))

    return [
        "ok" if extra < 1.0e-4 else "preempted",
        kind,
        t,
        t - q.t,
        max(abs(x - b)),
        min(w),
        min(feed),
        extra,
        min(steps, default=np.nan),
        txt(x),
        txt(w),
        txt(feed),
        "|".join(map(txt, Y)),
    ]


def muSP(s, a, x, t):
    return assessment(s, a, x, t)[0]


def contacts():
    rows = []
    cases = [
        (16, "LN NK", np.array([0.57, 0.04, 0.39])),
        (18, "NK KC", None),
        (519, "L LC C+R", None),
        (521, "NK K+R", None),
        (521, "NK R+N K+R", None),
        (522, "LN R LR", None),
        (522, "L LN LR", None),
        (523, "L LR K+R", np.array([0.45, 0.07, 0.48])),
        (523, "L K+R", None),
        (524, "N NK K+R", np.array([0.35, 0.57, 0.08])),
        (524, "N K+R", np.array([0.32, 0.21, 0.47])),
    ]
    for name, model in TESTS.items():
        law = muSP if name == "SP" else model
        for i, tags, x0 in cases:
            q = DATA[i]
            e = upper(law, q.s, q.a, np.asarray(q.x))[0] - q.t
            rows.append([name, i, q.s, q.a, q.t, e, tags, *solve(law, i, tags, x0)])
    save(
        "coexist",
        "law id s a Tref fixed tags status kind T error dx lever feed other minimum_probe x amounts feed_amounts solids",
        rows,
    )


def upper_fraction(t, delta):
    # Equilibrium fraction of a single species in a regular K-Rb solid.
    return brentq(
        lambda u: R * t * np.log(u) + 2500 * (1 - u) ** 2 - delta, 1.0e-12, 1.0
    )


def cap(i, lo, hi):
    if i == 524:
        # d_K from Na and (K,Na)F, minus pure K. Upper bound on x_Rb in K-Rb.
        z = np.exp(-HENRY["NK"][1] / (R * hi))
        assert z < HENRY["NK"][2]
        delta = R * hi * np.log1p(-z)
    else:
        # 2*fLR relative to unmixed pure solids decreases in T on this interval.
        slope = 2 * 14.093
        for vals in [STANDARD["LiF"], FUSION["F"]]:
            _, h, b, c, e, f = vals
            slope += b + 2 * c * hi + e * (1 + np.log(lo)) - min(f / hi**2, f / lo**2)
        assert slope < 0
        delta = 2 * (-18811 + 14.093 * hi) + raw("L", "F", hi).item() + fusion("F", hi)
    assert delta < 0
    return delta, 1 - upper_fraction(lo, delta)


def solid_bounds():
    out = []
    for i in (523, 524):
        q = DATA[i]
        for dt in (0.0, 10.0, 20.0):
            d, u = cap(i, q.t - dt, q.t + dt)
            for shift in (0.0, 0.005, 0.01, 0.02):
                use = 2 if i == 524 else 1
                required = q.x[use] - shift
                maximum = (1 - q.x[0] + shift) * u
                out.append(
                    [
                        i,
                        q.s,
                        q.t,
                        dt,
                        shift,
                        q.s[use],
                        d,
                        u,
                        maximum,
                        required,
                        required - maximum,
                    ]
                )
    save(
        "coexist_bound",
        "id s T dt dx species potential max_solid max_liquid required margin",
        out,
    )


def lower():
    out = []
    cuts = [r for r in pixels() if r[3] == "lower" and r[1] == "NKC"]
    for name, law in TESTS.items():
        for panel, s, case, event, u, ulo, uhi, t, lo, hi, *v in cuts:
            x = np.array(v[:3])
            spec = next(z for z in TAGS if z[1] == s)
            status, (y, T, A, lever, typ, other, _) = tie(spec, law)
            assert status == "ok" and typ == "eutectic"
            w = np.linalg.solve(A.T, x)
            out.append(
                [
                    name,
                    panel,
                    u,
                    t,
                    lo,
                    hi,
                    T,
                    T - t,
                    min(w),
                    min(w / lever),
                    upper(law, s, "F", x)[0],
                ]
            )
        # DSC S5 light ternary, reported as a lower eutectic.
        spec = next(z for z in TAGS if z[1] == "LNC" and z[2] == "light")
        status, (y, T, A, lever, typ, other, _) = tie(spec, law)
        x = np.asarray(DATA[13].x)
        w = np.linalg.solve(A.T, x)
        assert status == "ok" and typ == "eutectic"
        out.append(
            [
                name,
                "S5",
                x[1],
                730.2,
                np.nan,
                np.nan,
                T,
                T - 730.2,
                min(w),
                min(w / lever),
                upper(law, "LNC", "F", x)[0],
            ]
        )
        # S4 solidus, bulk K fraction 0.15. At first melting the K-Cs
        # Henrian solid has this composition. Its tangent fixes both potentials.
        q = 0.15

        def residual(z):
            x, t = z
            if not 0 < x < 1:
                return np.array([1.0e6, 1.0e6])
            return (
                law("KC", "F", np.array([x, 1 - x]), t)
                + raw("KC", "F", t)
                - np.array([10448.0, 0.0])
                - R * t * np.log([q, 1 - q])
            )

        sol = root(residual, [0.25, 930.0], tol=1e-11)
        assert max(abs(residual(sol.x))) < 1.0e-6
        x, T = sol.x
        z = np.array([x, 1 - x])
        v = solids("KC", "F", law("KC", "F", z, T), T)
        assert (
            abs(v["KC"][1][0] - q) < 1.0e-6 and max(u[0] for u in v.values()) < 1.0e-4
        )
        for ref in [r for r in read("dixon", "inputs") if r["event"] == "solidus"]:
            t = float(ref["T"])
            out.append(
                [
                    name,
                    "S4_" + ref["mode"],
                    q,
                    t,
                    t - 3,
                    t + 3,
                    T,
                    T - t,
                    1.0,
                    0.0,
                    upper(law, "KC", "F", np.array([q, 1 - q]))[0],
                ]
            )
    save(
        "coexist_lower",
        "law panel axis target lo hi lower error lever fraction upper",
        out,
    )


if __name__ == "__main__":
    solid_bounds()
    contacts()
    lower()
