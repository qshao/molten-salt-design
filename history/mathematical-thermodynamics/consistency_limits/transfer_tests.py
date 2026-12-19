"""Heavy binary screens. Reject grid failures before reporting balanced fits."""

import numpy as np
from base27 import R, save
from transfer_laws import (
    RULES,
    PIVOTS,
    ENTROPY,
    ratio,
    calculation,
    surface,
    drive,
    liquidus,
)
from independent_cs import X, TS, CLEAN, SIDE, rms
from drop_heat import PRINTED, points, slope, curvature, kernel
from shape_tests import turns
import heavy_transfer as ht


def caloric():
    out = []
    totals = []
    limits = []
    for j, x, y, b in PRINTED[4:]:
        j = int(j)
        t, h, s, n = points(j, x)
        p = x * ht.PURE[0] + (1 - x) * ht.PURE[j]
        th = ht.REF[j][1]
        w = kernel(t, s)
        peak = (w / np.diff(t)).max()
        H = -ht.prior(j, x, th)[1]
        # If CpE is nonnegative, the measured slope requires an energy budget
        # of at least slope excess / max density. Known origin may be in-window.
        limits.append(
            [
                j,
                x,
                th,
                H,
                t[0],
                t[-1],
                p,
                y - p,
                b,
                peak,
                (y - p) / peak,
                (y - p - b) / peak,
            ]
        )
    for key in RULES:
        for j in (3, 4):
            e = []
            for jj, x, y, b in PRINTED[4:]:
                if jj != j:
                    continue
                t, h, s, n = points(j, x)
                p = x * ht.PURE[0] + (1 - x) * ht.PURE[j]
                H = surface(j, x, key)(t)[1]
                exact = slope(t, s) @ H + p
                q = curvature(t, s)
                z = (exact - y) / b
                resp = slope(t, s / np.sqrt(n))
                residual = p * t + H - h
                # Center fixed-composition differences without fitting a free
                # standard-state intercept. All pairs have their own sd.
                i, k = np.triu_indices(len(t), 1)
                c = (residual[i] - residual[k]) / np.hypot(s[i], s[k])
                out.append(
                    [
                        j,
                        key,
                        x,
                        y,
                        b,
                        p,
                        exact,
                        z,
                        q @ H,
                        q @ h,
                        resp @ residual,
                        rms(c),
                        max(abs(c)),
                    ]
                )
                e.append(z)
            a, c, y, b = ht.BANDS[j]
            fun = surface(j, 0.5, key)
            pred = (fun(c)[1] - fun(a)[1]) / (c - a)
            totals.append(
                [
                    j,
                    key,
                    ratio(j, key),
                    len(e),
                    rms(e),
                    max(abs(np.asarray(e))),
                    pred,
                    y,
                    b,
                    (pred - y) / b,
                ]
            )
    save(
        "heavy_energy_budget",
        "j xLi anchor Hmag Tmin Tmax ideal excess scale max_density min_energy min_1scale",
        limits,
    )
    save(
        "heavy_slopes",
        "j key xLi printed scale ideal weighted error_scale curve observed_curve gap_sem pair_rms pair_max",
        out,
    )
    save("heavy_heat", "j key ratio n rms max excess pooled scale pooled_z", totals)


def screen(j, key, origin, entropy, x, t):
    g, h, c, d, u = calculation(j, x, key, entropy, origin=origin)(t)
    rel = 1 + x * (1 - x) * u / (R * t)
    cp = c + x * ht.PURE[0] + (1 - x) * ht.PURE[j]
    with_ends = np.pad(h, [(0, 0), (1, 1)])
    n = turns(with_ends)
    return [
        rel.min(),
        cp.min(),
        cp.max(),
        n.max(),
        sum(n > 1),
        h.min(),
        h.max(),
        t[np.argmin(rel) // len(x), 0],
        x[np.argmin(rel) % len(x)],
    ]


def experiments(j):
    labels, x, y, _ = ht.points(j)
    mask = np.ones(len(x), bool)
    if j == 3:
        return x, y, labels, {"historic": mask}
    lab = np.array(labels)
    return (
        np.r_[x, X],
        np.r_[y, TS],
        labels + ["OTU"] * len(X),
        {
            "historic": np.r_[mask, ~CLEAN & False],
            "OTU": np.r_[~mask, np.ones_like(CLEAN)],
            "resolved": np.r_[~mask, CLEAN],
            "American": np.r_[lab != "42_43", np.zeros_like(CLEAN)],
            "Russian": np.r_[lab != "39_44", np.zeros_like(CLEAN)],
        },
    )


def cases():
    for key in RULES:
        for e in ENTROPY:
            yield key, "base", e
    for key in ("induction", "trace", "dipole"):
        for o in PIVOTS[1:]:
            yield key, o, "base"
            yield key, o, "transverse"


def phases():
    status = []
    scores = []
    raw = []
    for j in (3, 4):
        x, y, label, sets = experiments(j)
        for key, origin, ent in cases():
            run = [j, key, origin, ent]
            shape = screen(
                j,
                key,
                origin,
                ent,
                np.linspace(0.005, 0.995, 199),
                np.linspace(732, 1360, 80)[:, None],
            )
            for carry in [True, False] if ent != "base" or origin != "base" else [True]:
                info = [*run, int(carry)]
                f = drive(j, x, key, ent, carry, origin=origin)
                t = np.linspace(600, 1360, 77)[:, None]
                grid = np.max(f(t), axis=0)
                changes = np.sum(np.diff(grid > 0, axis=0), axis=0)
                single = (grid[0] > 0) & (grid[-1] < 0) & (changes == 1)
                status.append([*info, *shape, sum(~single), max(changes)])
                if not single.all():
                    continue
                pred, side = liquidus(j, x, key, ent, carry, origin)
                residue = pred - y
                for i, (xx, tt) in enumerate(zip(x, y)):
                    raw.append(
                        [*info, label[i], i + 1, xx, tt, pred[i], residue[i], side[i]]
                    )
                for tag, u in sets.items():
                    err = residue[u]
                    bad = sum(side[u] != SIDE) if tag == "OTU" else sum(side[u] == 2)
                    scores.append(
                        [
                            *info,
                            tag,
                            len(err),
                            rms(err),
                            max(abs(err)),
                            np.mean(err),
                            np.mean(np.sort(abs(err))[-3:]),
                            bad,
                        ]
                    )
    save(
        "heavy_shapes",
        "j key origin entropy carry min_curvature min_cp max_cp Hturns multi_T min_h max_h least_T least_x outside max_cross",
        status,
    )
    save(
        "heavy_phases",
        "j key origin entropy carry sample n rms max bias top3 wrong_solid",
        scores,
    )
    save(
        "heavy_detail",
        "j key origin entropy carry label number xLi T prediction delta solid",
        raw,
    )


if __name__ == "__main__":
    caloric()
    phases()
