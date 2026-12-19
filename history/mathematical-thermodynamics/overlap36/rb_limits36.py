"""What can a temperature-only change of the symmetric edge actually fix?
Enclose inverse saturation values with all measured phase competitors.
"""

from itertools import combinations
import numpy as np
from ladder35 import R, read, save, ANIONS
from rubidium36 import boundary, MODELS, markers, polar, state_args, mixed
from solids36 import STANDARD, metrics
from rubidium36 import FUSION
from orientation36 import center

AXES = {
    a: [(x, t, ref) for s, b, x, t, ref in markers() if s == "LR" and a == b]
    for a in ANIONS
}


def modern():
    out = []
    score = []
    for name in MODELS:
        errors = {"cool": [], "heat": []}
        for row in read("kang", "inputs"):
            r = float(row["Rb_percent"]) / 100
            if r in (0.0, 1.0):
                continue
            y, p = boundary("NR", "Cl", [1 - r, r], name)
            for what in ("heat", "cool"):
                v = row["liquid_" + what]
                if v == "-":
                    continue
                ok = "*" not in v
                t = float(v.rstrip("*")) + 273.15
                out.append([name, what, int(ok), r, t, y, y - t, p])
                if ok:
                    errors[what].append(y - t)
        for k, z in errors.items():
            score.append([name, k, len(z), *metrics(z), np.mean(z)])
    save("kang", "law direction used fraction_Rb T calc error solid", out)
    save("kang_scores", "law direction n rms peak mean", score)


def f_by_t(row, t):
    _, h, b, c, e, f = row
    return h / t + b + c * t + e * np.log(t) + f / t**2


def bound_q(row, lo, hi):
    # Minimum H for the reference in the interval, including inverse term.
    _, h, b, c, e, f = row
    low = h - c * hi**2 - e * lo + np.minimum(2 * f / lo, 2 * f / hi)
    assert np.min(low) > 0
    return f_by_t(row, hi), f_by_t(row, lo)


def ratio(lo, hi, p, q):
    assert np.min(p) > 0
    return np.minimum(lo / p, lo / q), np.maximum(hi / p, hi / q)


def times(x, y, u, v):
    return np.minimum(np.minimum(x * u, x * v), np.minimum(y * u, y * v)), np.maximum(
        np.maximum(x * u, x * v), np.maximum(y * u, y * v)
    )


def bounds(a, i, part, nx=12, nt=8, graph=1, extra=0.0, more=0.0):
    """Enclose G^E(1/2,T)/T at a marker. Rows index disjoint eta intervals."""
    x, v, _ = AXES[a][i]
    xl, xh = x[0] + graph * (x[1:] - x[0]) + np.array([-more, more])
    tl, th = v[0] + graph * (v[1:] - v[0]) + np.array([-extra, extra])
    left, right = part[:-1, None, None], part[1:, None, None]
    tt = np.linspace(tl, th, nt + 1)
    xx = np.linspace(xl, xh, nx + 1)
    tl, th = tt[None, None, :-1], tt[None, None, 1:]
    al, ah = xx[None, :-1, None], xx[None, 1:, None]
    bl, bh = 1 - ah, 1 - al
    d, k, _, A, *_ = polar("LR", a)
    assert k[0] > k[1]
    q0 = k[1] + al * (k[0] - k[1])
    q1 = k[1] + ah * (k[0] - k[1])
    # Chemical-potential correction for pure radial response relative to A*x_L*x_R.
    v1 = 0.5 * k[0] * k[1] ** 2 * (d[0] - d[1]) ** 2
    v2 = 0.5 * k[1] * k[0] ** 2 * (d[0] - d[1]) ** 2
    m = A[0, 1]
    c1 = times(bl**2, bh**2, v1 / q1**2 - m, v1 / q0**2 - m)
    c2 = times(al**2, ah**2, v2 / q1**2 - m, v2 / q0**2 - m)
    r1 = times(left / th, right / tl, *c1)
    r2 = times(left / th, right / tl, *c2)
    h1 = bound_q(STANDARD["Li" + a], tl, th)
    h2 = bound_q(FUSION[a], tl, th)
    log1 = (R * np.log(al), R * np.log(ah))
    log2 = (R * np.log(bl), R * np.log(bh))
    g1 = tuple(r1[j] + log1[j] for j in range(2))
    g2 = tuple(r2[j] + log2[j] for j in range(2))
    den1 = (bl**2, bh**2)
    den2 = (al**2, ah**2)
    raw = []
    for g, h, de in [(g1, h1, den1), (g2, h2, den2)]:
        raw.append(ratio(*[g[j] + h[j] for j in range(2)], *de))
    h, b = (18811.0, -14.093) if a == "F" else (13445.0, -10.492)
    line = (h / th + b, h / tl + b)
    raw.append(
        ratio(
            *[0.5 * (g1[j] + g2[j]) + line[j] for j in range(2)],
            *[0.5 * (den1[j] + den2[j]) for j in range(2)],
        )
    )
    low = -0.25 * np.maximum.reduce([q[1] for q in raw])
    high = -0.25 * np.maximum.reduce([q[0] for q in raw])
    return np.min(low, axis=(1, 2)), np.max(high, axis=(1, 2)), tt[0], tt[-1]


def conflicts(a, part, graph, extra, more, nx=12, nt=8):
    """Worst separation for a fixed pair of witnesses, uniform in radial sharing."""
    b = [bounds(a, i, part, nx, nt, graph, extra, more) for i in range(len(AXES[a]))]
    d, k, _, A, p, *_ = polar("LR", a)
    _, _, eta, w, _, _ = state_args("LR", a, "S")
    B = (1 - eta) * A[0, 1] - w[0, 1]
    ceiling = (abs(A[0, 1] - B) + A[0, 1]) / 4
    out = []
    for i, j in combinations(range(len(b)), 2):
        lo1, hi1, t1, t2 = b[i]
        lo2, hi2, t3, t4 = b[j]
        dt = max(1 / t1 - 1 / t4, 1 / t3 - 1 / t2)
        if dt < 1.0e-14:
            continue
        gap = np.maximum(np.maximum(lo1 - hi2, lo2 - hi1), 0)
        n = gap.argmin()
        out.append(
            [
                i,
                j,
                gap[n],
                dt,
                gap[n] / dt,
                part[n],
                part[n + 1],
                ceiling,
                gap[n] - ceiling * dt,
            ]
        )
    return out


def census():
    hits = []
    grid = []
    for a in ANIONS:
        for i, (x, t, ref) in enumerate(AXES[a]):
            for eta in (0.0, 1 / 6, 1 / 3, 1.0):
                lo, hi, _, _ = bounds(a, i, np.array([eta, eta]), 1, 1, 0)
                np.testing.assert_allclose(lo, hi, atol=1.0e-10)
                pred = mixed("LR", a, [0.5, 0.5], t[0], "S")[1] / t[0]
                grid.append([a, i, ref, x[0], t[0], eta, lo.item(), pred])
        for label, rng in [
            ("S", [1 / 6, 1 / 6]),
            ("all", np.linspace(0, 1, 25)),
            ("local", [0.0, 0.0]),
            ("W", [1 / 3, 1 / 3]),
        ]:
            for graph, more in ((0, 0.0), (1, 0.0), (1, 0.01)):
                for extra in (0.0, 2.5, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 40.0):
                    data = conflicts(a, np.array(rng), graph, extra, more)
                    best = max(data, key=lambda v: v[4])
                    hits.append([a, label, graph, more, extra, *best])
    save(
        "rb_windows",
        "anion eta_range graph extra_x extra_T first second gap inverse required eta_lo eta_hi ceiling_S remaining",
        hits,
    )
    save("rb_required", "anion id source x T eta required S", grid)


def ablate():
    from scipy.optimize import brentq
    from rubidium36 import drives

    rows = []
    group = []
    for a in ANIONS:
        s = "LR"
        d, k, eta, w, args, chi = state_args(s, a, "S")
        for m in [
            "S",
            "independent",
            "concerted",
            "broad",
            "neutral",
            "no_entropy",
            "work_only",
            "no_strain_sharing",
        ]:

            def pot(x, t):
                u = mixed(s, a, x, t, "S")[0]
                baseline = sum(center(t, *v, False) for v in args)
                if m == "no_strain_sharing":
                    A = polar(s, a)[3][0, 1]
                    return u + eta * (
                        A * x[::-1] ** 2 - 0.5 * k * (d - x @ (k * d) / (x @ k)) ** 2
                    )
                f0, f1, f2 = [
                    center(t, coeff, h0, offset, False)
                    for (coef, h0, offset), coeff in zip(args, (6, 1, 1))
                ]
                alt = {
                    "S": baseline,
                    "independent": f0,
                    "concerted": f1,
                    "broad": f2,
                    "neutral": 0.0 * baseline,
                    "no_entropy": baseline - R * t * chi,
                    "work_only": -R * t * chi,
                }[m]
                return u + (alt[0, 1] - baseline[0, 1]) * x[::-1] ** 2

            err = []
            for i, (xx, v, ref) in enumerate(AXES[a]):
                x = np.array([xx[0], 1 - xx[0]])

                def fun(t):
                    q = drives(s, a, pot(x, t), t)
                    return max(q.values())

                y = (
                    brentq(fun, 260.0, 1550.0)
                    if fun(260) > 0 and fun(1550) < 0
                    else np.nan
                )
                rows.append([m, a, i, ref, *x, v[0], y, y - v[0]])
                err.append(y - v[0])
            ok = np.isfinite(err)
            group.append(
                [m, a, len(err), ok.sum(), *metrics(err), *metrics(np.asarray(err)[ok])]
            )
    save("rb_changes", "law anion index citation xLi xRb T calc error", rows)
    save("rb_ablations", "law anion n bracketed rms peak finite_rms finite_peak", group)


if __name__ == "__main__":
    modern()
    census()
    ablate()
