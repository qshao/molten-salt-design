"""Unfitted binary controls and the price of differences between phase data."""

import numpy as np
from scipy.optimize import root
from base28 import save, SCORE, metrics
from assembly import Mix
from competition import inv, highest, Crust
from evidence import markers, dixon
import phase

INIT = dict(
    LN=(0.61, 920),
    LK=(0.51, 760),
    NK=(0.4, 990),
    NR=(0.328, 940),
    NC=(0.24, 880),
    KC=(0.43, 900),
)


def two(x):
    return np.stack((x, 1.0 - x), axis=-1)


def crossing(c):
    k = c.model.sys
    if k == "KR" and "RK" in c.phases:
        # A congruent minimum of liquid and solid solution.
        def r(z):
            x, t = z
            d, s, h = c.prepare(two(x))(t, True)
            return [d[0] / 1.0e4, s[0, 0] - x]

        z = root(r, [0.13, 1064], tol=1.0e-10)
        assert np.max(abs(z.fun)) < 1.0e-8
        x, t = z.x
        return "congruent", x, t, x, x
    x, t = INIT.get(k, (0.5, 850))
    z = inv(c, c.phases, [x, 1 - x], t)
    return z["kind"], z["x"][0], z["t"], *z["solids"][:, 0]


def solidus(c, target, tie):
    """First liquid on the Cs-rich side. Test if a two-solid tie already spans the bulk."""
    if tie[-1] - 1.0e-8 <= target <= tie[-2] + 1.0e-8:
        return "tie", tie[1], tie[2]

    def r(z):
        x, t = z
        d, s, h = c.prepare(two(x))(t, True)
        return [d[1] / 1.0e4, s[1, 0] - target]

    z = root(r, [0.24, 930], tol=1.0e-10)
    assert np.max(abs(z.fun)) < 1.0e-8
    x, t = z.x
    assert c.prepare(two(x))(t).max() < 1.0e-4 and x > target
    return c.phases[1], x, t


def graph(group):
    return np.array([m[4:] for m in markers() if m[:2] == ("L6", group)]).T


def kobs(c, w):
    rows = []
    for mode in ("heat", "cool"):
        for event in ("liquidus", "solidus", "eutectic"):
            data = dixon(4, event, mode)
            x, t, a = np.array(
                [[float(r[i]) for i in ("K", "T", "width")] for r in data]
            ).T
            if event == "liquidus":
                g, p, _, _ = highest(c.prepare(two(x)), scan=True)
                z = [(c.phases[i], xx, v) for i, xx, v in zip(p, x, g, strict=True)]
            else:
                z = [solidus(c, xx, w) for xx in x]
            for xx, u, b, (y, at, v) in zip(x, t, a, z, strict=True):
                rows.append([mode, event, xx, u, b, y, at, v, v - u, (v - u) / b])
    return rows


def cases():
    # 'short' on LN retains the equimolar historical coefficients.
    for system in ("LN", "LK", "NK", "NR", "KR", "NC", "KC"):
        for ref in ("SP", "D"):
            options = [("vector", "edge")]
            if system == "LK":
                options.extend([("legacy", "edge"), ("legacy", "classic")])
            if system in ("LN", "NR", "NC"):
                options.append(("vector", "short"))
            for law, size in options:
                for ss in {
                    "LN": ["solution", "none"],
                    "NK": ["solution", "none"],
                    "KC": ["solution", "henry", "none"],
                    "KR": ["solution", "none"],
                }.get(system, ["solution"]):
                    yield Crust(Mix(system, law, size=size), ref, ss)
            if system == "NC":
                for name in ("zero_none_none",) + tuple(
                    h + "_" + ch + "_" + m
                    for h in ("SP", "zero")
                    for ch in ("axial", "trans", "opposed")
                    for m in ("pim", "screen", "volume", "alpha")
                ):
                    yield Crust(Mix("NC", nc=name), ref)


def constraints():
    # At any x interval impose a maximum |dT/dx| and graph reading tolerances.
    # Every pair provides a lower bound on the largest remaining vertical deviation.
    pts = [(event, *r) for event in ("upper", "square") for r in graph(event).T]
    for i, a in enumerate(pts):
        for b in pts[:i]:
            if a[0] == b[0] or abs(a[1] - b[1]) > 0.08:
                continue
            y1, x, t, low, h, u, v = a
            y2, z, s, j, k, p, q = b
            dt = max(u - q, p - v, 0)
            dx = max(abs(h - j), abs(low - k))
            yield [
                y1,
                x,
                t,
                y2,
                z,
                s,
                abs(x - z),
                abs(t - s),
                dt,
                dx,
                dt / dx,
                *[max(dt - m * dx, 0) / 2 for m in (500, 1000, 2000)],
            ]


def sampling(c):
    x = np.linspace(0.0001, 0.9999, 1001)
    b = c.model.build(two(x), True)
    t = np.arange(650.0, 1351, 25)[:, None]
    return b.curvature(t).min(), (b.bulk(t)[2] + two(x) @ c.model.cp(c.ref)).min()


def main():
    controls = dict(zip(("LN", "LK", "NK"), phase.markers(), strict=True))
    rows = []
    detail = []
    at = []
    cs = []
    for c in cases():
        m = c.model
        sys = m.sys
        key = [sys, m.law, m.size, m.nc, m.count, c.ref, c.ss]
        w = crossing(c)
        at.append([*key, *w, *sampling(c)])
        if sys == "KC":
            data = kobs(c, w)
            cs.extend([key + r for r in data])
            obs = [
                (
                    mode,
                    np.array(
                        [
                            [r[2], r[3]]
                            for r in data
                            if r[0] == mode and r[1] == "liquidus"
                        ]
                    ).T,
                )
                for mode in ("heat", "cool")
            ]
        elif sys in controls:
            obs = [("earlier", controls[sys])]
        elif sys == "NC":
            obs = [(group, graph(group)) for group in ("upper", "square")]
        else:
            continue
        for group, data in obs:
            x, t, *px = data
            if sys == "NC":
                x = 1 - x
            v, i, s, h = highest(c.prepare(two(x)), scan=True)
            e = v - t
            ix = np.argmax(abs(e))
            d = abs(e)
            if px:
                lo, hi, u, y = px
                a = highest(c.prepare(two(1 - lo)))[0]
                b = highest(c.prepare(two(1 - hi)))[0]
                # On an interval crossing the invariant include the minimum.
                low = np.where(
                    (1 - hi < w[1]) & (1 - lo > w[1]), w[2], np.minimum(a, b)
                )
                d = np.maximum(0, np.maximum(u - np.maximum(a, b), low - y))
            rows.append(
                [
                    *key,
                    group,
                    len(x),
                    *metrics(e),
                    x[ix],
                    e[ix],
                    h.min(),
                    *metrics(d)[::4],
                ]
            )
            for r in range(len(x)):
                detail.append(
                    [
                        *key,
                        group,
                        x[r],
                        t[r],
                        v[r],
                        e[r],
                        c.phases[i[r]],
                        s[r, 0],
                        h[r],
                        d[r],
                    ]
                )
    fields = "sys law size nc count ref ss "
    save(
        "control_scores",
        fields + "group n " + SCORE + " worst_x signed_worst min_L read_rms read_peak",
        rows,
    )
    save(
        "control_points",
        fields + "group x T pred error phase y latent read_abs",
        detail,
    )
    save("control_ties", fields + "kind x T y1 y2 min_K min_Cp", at)
    save(
        "control_KCs",
        fields + "mode event xK T width phase liquid_xK pred error scaled",
        cs,
    )
    save(
        "NaCs_pairs",
        "type1 xCs1 T1 type2 xCs2 T2 dx dT min_dT max_dx min_slope floor500 floor1000 floor2000",
        constraints(),
    )


if __name__ == "__main__":
    main()
