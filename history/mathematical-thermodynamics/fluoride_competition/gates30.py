"""Fixed thermodynamic tests. No optimization of model parameters."""

from functools import lru_cache
from dataclasses import replace
import numpy as np
from scipy.special import xlogy
from base30 import MAIN, BG, save, R, X, N, T, U, feed, pure
from shell30 import Law, correction
from separation import support, scenario, solidcases, Y
from cycle29 import pure_plane
from vapor28 import infer

Z = 0.035
TEST = 659.15
V = (1 - Z) * X + Z * N
FEED = feed(U)
LO, HI = [infer(p)[2] for p in (0.502, 0.538)]


def laws():
    yield None
    for key in (
        "shared",
        "fixed",
        "cloud",
        "charge",
        "wall",
        "pair",
        "vib",
        "shared+charge+vib",
        "wall+shared+charge+vib",
        "vector",
        "uniform",
        "vector+charge+vib",
    ):
        for z in [6] if "vector" in key or "uniform" in key else [4, 6, 8]:
            for mode in ["random", "free", "balance"]:
                for weighted in [False, True]:
                    yield Law(key, z, mode, weighted)


def label(law):
    return law.label if law else "none"


def mixture(c, x, t):
    return c.model.build(x).bulk(t)[0] + R * t * xlogy(x, x).sum(-1)


@lru_cache(None)
def solid(t, h):
    f = (1 - Z) * t / h
    side = []
    for ref, mid, ss, offset, *_ in solidcases(t):
        if ss == "absent":
            continue
        c = replace(MAIN, reference=ref, middle=mid).crust("LNKC")
        side.append(V @ offset - f * pure_plane(c, h))
    assert len(side) == 33
    dv, eps = scenario(np.stack([V]), t)
    dx, _ = scenario(np.stack([X]), h)
    return max(side), dv[0] - f * dx[0], eps


@lru_cache(None)
def fixed(bg, t, h):
    c = BG[bg]
    f = (1 - Z) * t / h
    gx, gy, gv = mixture(c, np.stack([X, Y, V]), t)
    g3 = mixture(c, X, h)
    off = support(c, t)[0]
    d = gv + V @ off
    b = g3 + pure_plane(c, h)
    mu = c.model.build(FEED).partials(T)[0, -1]
    return gx + X @ off, gy + Y @ off, d, b, d - f * b, gv - f * g3, mu


def pressure(m):
    a, b = pure(T)
    z = U * np.exp(m / (R * T))
    return a * z + 2 * b * z * z


@lru_cache(None)
def q(law, proj, tag, t):
    return correction(law, dict(x=X, y=Y, v=V, p=FEED)[tag], t, proj)


def evaluate(law, proj, bg, t, h):
    f = (1 - Z) * t / h
    dx, dy, d, b, cycle, raw, m = fixed(bg, t, h)
    s, delta, eps = solid(t, h)
    gx, hx, cx = q(law, proj, "x", t)[0]
    gy = q(law, proj, "y", t)[0][0]
    gv = q(law, proj, "v", t)[0][0]
    gh = q(law, proj, "x", h)[0][0]
    mu = q(law, proj, "p", T)[1][-1]
    change = gv - f * gh
    vals = raw + change + s + delta
    ok = (m + mu + eps >= LO) & (m + mu + eps <= HI)
    return [
        label(law),
        proj,
        bg,
        t,
        h,
        gx,
        hx,
        cx,
        gy,
        mu,
        pressure(m + mu),
        dx + gx,
        dy + gy,
        d + gv,
        b + gh,
        cycle + change,
        vals.max(),
        ok.sum(),
        vals[ok].max() if ok.any() else "",
        ((vals >= 0) & ok).sum(),
        (gv - (1 - Z) * gx) / Z,
    ]


FIELDS = "law projection bg T high QX HX CpX QY dmu pressure DX DY DV BX cycle upper pressure_count joint_upper joint_count insertion"


def main():
    rows = []
    for law in laws():
        for proj in ("kohler", "muggianu"):
            for bg in BG:
                rows.append(evaluate(law, proj, bg, TEST, 661.2))
    save("gates", FIELDS, rows)
    cases = []
    for t, h in [(651.75, 661.2), (659.15, 666.2), (659.15, 671.2), (661.55, 666.2)]:
        for law in laws():
            for proj in ("kohler", "muggianu"):
                for bg in BG:
                    cases.append(evaluate(law, proj, bg, t, h))
    save("temperatures", FIELDS, cases)


if __name__ == "__main__":
    main()
