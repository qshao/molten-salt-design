"""Liquidus turns, simultaneous solids and normal freezing across 20 binaries."""

from itertools import product
import os
import multiprocessing as mp
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from ladder35 import ANIONS, save
from solids36 import raw, metrics
from rubidium36 import fusion, mixed, boundary, drives, PAIRS
from compatible36 import phase
from cage36 import PAIRS as ORIGINAL
from audit36 import DATA, LAWS

LAW = {**LAWS, "SP": "SP"}
ALL = ORIGINAL + PAIRS
N = 1000
REF = {q.id: q for q in DATA if q.tag == "anchor"}


def trace(item):
    m, s, a = item
    law = LAW[m]

    def liquid(u):
        if u in (0, 1):
            k = s[0] if u else s[1]
            return brentq(
                lambda t: fusion(a, t) if k == "R" else raw(k, a, t).item(),
                700.0,
                1400.0,
            ), k
        x = np.array([u, 1 - u])
        return boundary(s, a, x, law) if isinstance(law, str) else phase(law, s, a, x)

    def envelope(u, t, frac=None):
        x = np.array([u, 1 - u])
        mu = mixed(s, a, x, t, law)[0] if isinstance(law, str) else law(s, a, x, t)
        return max((v, k) for k, v in drives(s, a, mu, t, fractions=frac).items())

    def location(u, t, name):
        frac = {}
        if u in (0, 1):
            return u
        v, k = envelope(u, t, frac)
        assert abs(v) < 1.0e-5
        return frac[name]

    grid = np.linspace(0, 1, N + 1)
    profile = [liquid(u) for u in grid]
    temp = np.array([q[0] for q in profile])
    missing = np.sum(~np.isfinite(temp))
    sides = []
    changes = []
    peaks = []
    signatures = []
    slopes = []
    bad = good = scans = warnings = 0
    for j, (t, k) in enumerate(profile):
        u = grid[j]
        y = lo = hi = np.nan
        if j in (0, N) or not np.isfinite(t):
            y = u if j in (0, N) else np.nan
            sides.append([m, s, a, u, t, k, y, lo, hi, ""])
            continue
        y = location(u, t, k)
        dt = 0.002
        lo, hi = -np.diff([envelope(u, t + h)[0] for h in (-dt, 0, dt)]) / dt
        slopes.extend([lo, hi])
        scans_here = ""
        if j % 4 == 2:
            values = np.array(
                [envelope(u, v)[0] for v in np.arange(400.0, 1551.0, 25.0)]
            )
            scans_here = np.sum(np.diff(values > 0))
            scans += 1
            warnings += int(values[0] < 0 or values[-1] > 0 or scans_here != 1)
        if j > 1 and np.isfinite(temp[j - 1]):
            prev = sides[-1]
            if prev[5] != k or abs(prev[6] - y) > 0.15:
                left, right = grid[j - 1], u
                for it in range(35):
                    mid = (left + right) / 2
                    v, n = liquid(mid)
                    if n == prev[5] and abs(location(mid, v, n) - prev[6]) < 0.15:
                        left = mid
                    else:
                        right = mid
                z = (left + right) / 2
                tz = liquid(z)[0]
                solid = []
                for sign in (-1.0, 1.0):
                    w = z + 2.0e-7 * sign
                    tw, kw = liquid(w)
                    solid.extend([kw, location(w, tw, kw)])
                y0, y1 = solid[1], solid[3]
                typ = "eutectic" if min(y0, y1) < z < max(y0, y1) else "peritectic"
                changes.append([m, s, a, z, tz, typ, *solid])
                signatures.append(typ[0])
            elif (prev[6] - prev[3]) * (y - u) > 0:
                good += 1
                bad += int((y - u) * (t - prev[4]) < -1.0e-10)
        sides.append([m, s, a, u, t, k, y, lo, hi, scans_here])
    d = np.diff(temp)
    for i in np.where(d[1:] * d[:-1] < 0)[0] + 1:
        sign = np.sign(d[i])
        opt = minimize_scalar(
            lambda z: sign * liquid(z)[0],
            bounds=(grid[i - 1], grid[i + 1]),
            method="bounded",
            options={"xatol": 1e-12},
        )
        peaks.append(
            [
                m,
                s,
                a,
                opt.x,
                opt.fun * sign,
                "min" if sign == 1 else "max",
                liquid(opt.x)[1],
            ]
        )
    val, xmin, kind = min(
        [(temp[0], 0.0, "end"), (temp[-1], 1.0, "end")]
        + [(q[4], q[3], q[5]) for q in peaks]
    )
    if missing:
        val, xmin, kind = np.nan, np.nan, "incomplete"
    ref = REF.get(s + a)
    x0, t0, fx = (ref.x[0], ref.t, liquid(ref.x[0])[0]) if ref else (np.nan,) * 3
    summary = [
        m,
        s,
        a,
        missing,
        kind,
        val,
        xmin,
        len(peaks),
        len(changes),
        "".join(signatures),
        min(slopes),
        good,
        bad,
        scans,
        warnings,
        t0,
        x0,
        fx,
        val - t0,
        xmin - x0,
        fx - t0,
    ]
    return summary, sides, changes, peaks


def main():
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        tabs = pool.map(trace, product(LAW, ALL, ANIONS), chunksize=1)
    cols = "law s a "
    rows = [v[0] for v in tabs]
    save(
        "topology",
        cols
        + "missing kind Tmin xmin turns changes sequence min_ds tested wrong scans warnings Tref xref fixed dT dx dfixed",
        rows,
    )
    for i, (k, header) in enumerate(
        [
            ("grid", "x T phase y low_s high_s crossings"),
            ("switch", "x T type left yl right yr"),
            ("turn", "x T type phase"),
        ],
        start=1,
    ):
        save("topology_" + k, cols + header, [q for tab in tabs for q in tab[i]])
    stats = []
    for m in LAW:
        for subset in ("all", "original", "Rb"):
            r = [
                q
                for q in rows
                if q[0] == m and (subset == "all" or (subset == "Rb") == ("R" in q[1]))
            ]
            anchors = [q for q in r if np.isfinite(q[-4])]
            stats.append(
                [
                    m,
                    subset,
                    len(r),
                    len(anchors),
                    min(q[10] for q in r),
                    *[sum(q[i] for q in r) for i in (3, 11, 12, 13, 14)],
                    *[
                        v
                        for j in (-3, -2, -1)
                        for v in metrics([z[j] for z in anchors])
                    ],
                ]
            )
    save(
        "topology_stats",
        "law subset systems references min_ds missing tested wrong scans warnings min_rms min_peak dx_rms dx_peak fixed_rms fixed_peak",
        stats,
    )


if __name__ == "__main__":
    main()
