"""Entropy terms that reflect matching of unlike local environments."""

import numpy as np
from scipy.optimize import root
from base27 import R, save
from transfer_laws import entropy, TM, refs, surface, drive, calculation
from transfer_tests import experiments, rms
from invariant_test import junction, SOLID

LI = 1121.3459511275935
RULES = (
    "base",
    "match",
    "mean",
    "local",
    "midpoint",
    "transverse",
    "screened",
    "match_transverse",
    "supply",
    "supply_scalar",
    "supply_mean",
    "supply_local",
    "supply_matched",
    "supply_paired",
    "supply_field",
)
LAWS = ("induction", "trace", "coherent", "finite_Tm")


def correction(j, key, x, rule):
    P = 4 * x * (1 - x)
    mismatch = (1 - 2 * x) ** 2
    old = refs(j, x)[1]
    if rule == "base":
        return 0.0 * x
    if rule.startswith("supply"):
        if j == 3:
            rule = {"supply_mean": "mean", "supply_local": "local"}.get(rule, "match")
        else:
            rule = {
                "supply_scalar": "scalar",
                "supply_matched": "screened",
                "supply_paired": "paired",
                "supply_field": "field",
            }.get(rule, "transverse")
    if rule == "match":
        return -old * mismatch
    if rule in ("mean", "local", "midpoint"):
        fun = surface(j, x, key)
        ref = surface(j, x, "old")

        def offset(t):
            return (ref(t)[0] - fun(t)[0]) / t

        if rule == "midpoint":
            return mismatch * offset(x * LI + (1 - x) * TM[j])
        w = x if rule == "local" else 0.5
        return mismatch * (w * offset(LI) + (1 - w) * offset(TM[j]))
    if rule == "screened":
        return entropy(j, x, "transverse") * P
    if rule == "paired":
        return entropy(j, x, "transverse") * (2 - P)
    if rule == "match_transverse":
        return -old * mismatch + entropy(j, x, "transverse")
    return entropy(j, x, rule)


def offsets(j, key, x, rule):
    step = 0.0002
    z = x[..., None] + np.arange(-2, 3) * step
    q = correction(j, key, z, rule)
    d = (q[..., 0] - 8 * q[..., 1] + 8 * q[..., 3] - q[..., 4]) / (12 * step)
    dd = (-q[..., 0] + 16 * q[..., 1] - 30 * q[..., 2] + 16 * q[..., 3] - q[..., 4]) / (
        12 * step**2
    )
    v = correction(j, key, np.asarray(0.5), rule)
    r = q[..., 2] + (SOLID[:, None] - x) * d
    # Carry the equimolar change to the solid, to preserve the AB congruent
    # reference exactly. This is a solid entropy convention.
    r[2] -= v
    return r, dd


def force(j, key, x, rule):
    v, _ = offsets(j, key, x, rule)
    base = drive(j, x, key)

    def at(t):
        return base(t) + t * v

    return at


def crossings(f):
    a, b = 620.0, 1350.0
    for _ in range(38):
        t = (a + b) * 0.5
        ok = np.max(f(t), axis=0) > 0
        a = np.where(ok, t, a)
        b = np.where(ok, b, t)
    return t, np.argmax(f(t), axis=0)


def double(j, key, rule, i):
    def residual(v):
        return force(j, key, np.array([v[0]]), rule)(v[1])[[i, 2], 0]

    s = root(residual, junction(j, i), tol=1.0e-9)
    x, t = s.x
    if max(abs(s.fun)) > 0.01 or not 0.001 < x < 0.999:
        return np.nan, np.nan, np.nan
    return x, t, force(j, key, np.array([x]), rule)(t)[1 - i, 0]


def main():
    records = []
    checks = []
    shifts = []
    detail = []
    for j in (3, 4):
        x, y, label, sets = experiments(j)
        z = np.linspace(0.005, 0.995, 199)
        t = np.linspace(732.9, 1360.0, 81)[:, None]
        for key in LAWS:
            curvature = calculation(j, z, key)(t)[4] / t
            base = drive(j, z, key)
            ts = np.linspace(620, 1350, 74)[:, None]
            plain = base(ts)
            for rule in RULES:
                args = [j, key, rule]
                v, d = offsets(j, key, z, rule)
                g = 1 + z * (1 - z) * (curvature + d) / R
                f = plain + v[:, None] * ts
                num = np.sum(np.diff(np.max(f, axis=0) > 0, axis=0), axis=0)
                a, b = (
                    correction(j, key, z, rule),
                    np.unravel_index(g.argmin(), g.shape),
                )
                checks.append(
                    [
                        *args,
                        a.min(),
                        a.max(),
                        g.min(),
                        t[b[0], 0],
                        z[b[1]],
                        sum(num != 1),
                        num.max(),
                    ]
                )
                if num.min() < 1:
                    continue
                pred, side = crossings(force(j, key, x, rule))
                delta = pred - y
                for ref, xx, tt, u, m in zip(label, x, y, pred, side):
                    detail.append([*args, ref, xx, tt, u, u - tt, m])
                for name, mask in sets.items():
                    v = delta[mask]
                    records.append(
                        [
                            *args,
                            name,
                            len(v),
                            rms(v),
                            max(abs(v)),
                            np.mean(np.sort(abs(v))[-3:]),
                            np.mean(v),
                            sum(abs(v) > 5),
                            sum(abs(v) > 15),
                        ]
                    )
                if rule in (
                    "base",
                    "match",
                    "transverse",
                    "supply",
                    "supply_local",
                    "supply_paired",
                ):
                    for i in (0, 1):
                        x0, t0 = junction(j, i)
                        u, m, n = double(j, key, rule, i)
                        shifts.append([*args, i, u, m, u - x0, m - t0, n])
    save(
        "imbalance_phases",
        "j key rule sample n rms max top3 bias over5 over15",
        records,
    )
    save("imbalance_detail", "j key rule ref xLi T calculated delta side", detail)
    save(
        "imbalance_shape",
        "j key rule min_G_T max_G_T min_rel T xLi failures max_cross",
        checks,
    )
    save("imbalance_contacts", "j key rule terminal xLi T dx dT third", shifts)


if __name__ == "__main__":
    main()
