"""Additional binary edge data from SP Figs 6-10 and the solution-branch proof."""

import numpy as np
from scipy.optimize import root, brentq
from base28 import read, IN, save, R, SCORE, metrics
from competition import conf, redlich, order, branch, highest, Crust
from controls28 import crossing, solidus, two
from assembly import Mix


def old():
    axes = {r["system"]: r for r in read("sp_axes", IN)}
    for r in read("sp_pixels", IN):
        k = r["system"]
        a = axes[k]
        x0, x1, y0, y1, hi, lo = [
            float(a[q]) for q in "left right top bottom thi tlo".split()
        ]
        p, y = float(r["x"]), float(r["y"])
        x = (p - x0) / (x1 - x0)
        if a["axis"] != k[0]:
            x = 1 - x
        t = 273.15 + hi + (lo - hi) * (y - y0) / (y1 - y0)
        yield (
            k,
            r["event"],
            int(p),
            int(y),
            x,
            t,
            6 / (x1 - x0),
            6 * (hi - lo) / (y1 - y0),
        )


def direct(c, y):
    # RC is a single solid solution with a strictly convex liquid and crystal.
    def eq(v):
        x, t = v
        d, s, h = c.prepare(two(x))(t, True)
        return d[0] / 1.0e4, s[0, 0] - y

    q = root(eq, [y * 0.95, 970 + 90 * y], tol=1.0e-10)
    assert np.max(abs(q.fun)) < 1.0e-8
    return "CR", *q.x


def solvus(c, y):
    if c.ss == "solution":

        def f(t):
            v = R * t * np.log(y / (1 - y)) + order(y)
            return branch(v, t, "Cs")[1] - branch(v, t, "K")[1]

        if f(550) * f(1300) > 0:
            return "below550", np.nan, np.nan
        return "solid", np.nan, brentq(f, 550.0, 1300.0)
    if c.ss == "henry":
        return "solid", np.nan, -10448 / (R * np.log(y))
    return "missing", np.nan, np.nan


def run(c, group, x):
    if group == "upper":
        v, i, s, h = highest(c.prepare(two(x)), scan=True)
        return [(c.phases[a], b, t) for a, b, t in zip(i, s[:, 0], v, strict=True)]
    if group == "lower":
        if c.model.sys == "KC" or c.ss == "none":
            tie = crossing(c)
            return [solidus(c, y, tie) for y in x]
        return [direct(c, y) for y in x]
    if group == "solvus":
        return [solvus(c, y) for y in x]
    raise ValueError(group)


def certificate():
    # RT + y(1-y)H'' is a quartic. Check endpoints and derivative roots.
    from numpy.polynomial import Polynomial as Poly

    x = Poly([0.0, 1.0])
    f = R * 550 + x * (1 - x) * (-22600 + 300000 * x - 600000 * x * x)
    for name, low, h in [("Cs", 0, 0.45), ("K", 0.99, 1)]:
        u = np.r_[
            low,
            h,
            [
                z.real
                for z in f.deriv().roots()
                if abs(z.imag) < 1.0e-10 and low <= z.real <= h
            ],
        ]
        m = u[np.argmin(f(u))]
        yield name, 550, low, h, m, f(m)
    # Bound G - chord from below by exact sampled minimum minus |derivative|*step/2.
    T = 1400

    def energy(y):
        return R * T * conf(y) + redlich(y)

    a, b = 0.28, 0.997
    v = (energy(b) - energy(a)) / (b - a)
    low, h = 0.45, 0.99
    z = np.linspace(low, h, 54001)
    g = energy(z) - energy(a) - v * (z - a)
    # |q'| <= 11300+150000+200000, entropy term <= RT ln 99
    cap = 361300.0 + R * T * np.log(99) + abs(v)
    yield "above_chord", T, low, h, z[g.argmin()], g.min() - cap * (z[1] - z[0]) / 2


def main():
    data = list(old())
    save("sp_markers", "sys event px py x T dx dt", data)
    save("solid_intervals", "bound T lo hi at lower", certificate())
    scores = []
    points = []
    for sys in ("NR", "NC", "KC", "KR", "RC"):
        for ref in ("SP", "D"):
            variants = [("edge", "SP")]
            if sys in ("NR", "NC"):
                variants.append(("short", "SP"))
            if sys == "NR":
                variants.append(("lean", "SP"))
            if sys == "NC":
                variants += [
                    ("edge", a)
                    for a in [
                        "SP_axial_screen",
                        "SP_opposed_screen",
                        "zero_trans_screen",
                        "zero_axial_alpha",
                    ]
                ]
            for size, nc in variants:
                for ss in (
                    ["solution", "none", "henry"]
                    if sys == "KC"
                    else ["solution", "none"]
                    if sys in ("KR", "RC")
                    else ["solution"]
                ):
                    c = Crust(Mix(sys, size=size, nc=nc), ref, ss)
                    for group in ("upper", "lower", "solvus"):
                        d = [r for r in data if r[:2] == (sys, group)]
                        if not d:
                            continue
                        x, t, dx, dt = np.array([v[4:] for v in d]).T
                        z = run(c, group, x)
                        key = [sys, ref, size, nc, ss, c.model.count, group]
                        e = []
                        for u, w, p, r in zip(x, t, dt, z, strict=True):
                            phase, q, y = r
                            if np.isfinite(y):
                                e.append(y - w)
                            points.append([*key, u, w, phase, q, y, y - w, p])
                        if e:
                            scores.append(
                                [
                                    *key,
                                    len(e),
                                    len(x),
                                    *metrics(np.array(e)),
                                    np.nan
                                    if len(e) != len(x)
                                    else x[np.argmax(np.abs(e))],
                                ]
                            )
    head = "sys ref size nc ss count event "
    save("sp_scores", head + "valid n " + SCORE + " worst_x", scores)
    save("sp_compare", head + "x T phase partner_x pred err read_T", points)


if __name__ == "__main__":
    main()
