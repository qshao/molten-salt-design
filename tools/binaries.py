"""Five common-anion binaries. Fixed published excess functions, no fitting."""

from pathlib import Path
import csv
import math
import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "history/mathematical-thermodynamics/overlap36/inputs"
PANEL = ROOT / "history/research-cycles/frontiers/results/forecast/local.csv"
R = 8.314462618
X = P([0, 1])
Z = X * (1 - X)
SALTS = {
    "LK-Cl": ("LiCl", "KCl"),
    "LK-F": ("LiF", "KF"),
    "NC-Cl": ("NaCl", "CsCl"),
    "NC-F": ("NaF", "CsF"),
    "NR-F": ("NaF", "RbF"),
}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with (ROOT / "results" / (name + ".csv")).open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


REF = {
    r["salt"]: tuple(float(r[k]) for k in ["a", "b", "c", "e", "f"])
    for file in ("fusion", "rb_fusion")
    for r in read(DATA / (file + ".csv"))
}


def fields(key):
    pair, halide = key.split("-")
    rb = "R" in pair
    file = "rb_sp.csv" if rb else "sangster.csv"
    (r,) = (r for r in read(DATA / file) if r["s"] == pair and r["a"] == halide)
    u = 1 - X if rb or r["x"] != pair[0] else X

    def expand(symbol):
        return Z * P([float(r.get(symbol + str(i), 0)) for i in range(3)])(u)

    return expand("h"), expand("s")


def partial(poly, i):
    return poly + (1 - i - X) * poly.deriv()


def fusion(salt, t):
    a, b, c, e, f = REF[salt]
    return a + t * (b + c * t + e * math.log(t)) + f / t


def solve(key, x, h, s):
    H, S = [[partial(p, i)(x) for i in (0, 1)] for p in (h, s)]

    def mu(t):
        return [
            fusion(salt, t) + H[i] + t * (R * math.log(frac) - S[i])
            for i, (salt, frac) in enumerate(zip(SALTS[key], [x, 1 - x]))
        ]

    low = 744 if key == "NC-Cl" else 600
    t = brentq(lambda t: max(mu(t)), low, 1300)
    i = int(np.argmax(mu(t)))
    a, b, c, e, f = REF[SALTS[key][i]]
    dh = a - c * t * t - e * t + 2 * f / t + H[i]
    return t, SALTS[key][i], dh


def minimum(p, lo=0.0, hi=1.0):
    points = [lo, hi] + [
        float(u.real)
        for u in p.deriv().roots()
        if abs(u.imag) < 1e-9 and lo < u.real < hi
    ]
    return min(p(u) for u in points)


def stability(key, h, s):
    lo = 744 if key == "NC-Cl" else 600
    hi = 1300
    gamma = min(minimum(1 + Z * (h.deriv(2) / t - s.deriv(2)) / R) for t in [lo, hi])
    heats = []
    for i, salt in enumerate(SALTS[key]):
        a, b, c, e, f = REF[salt]
        # concave fusion enthalpies on each interval
        assert -2 * c + 4 * max(f, 0) / lo**3 < 0
        heats.append(
            min(a - c * t * t - e * t + 2 * f / t for t in [lo, hi])
            + minimum(partial(h, i))
        )
    assert gamma > 0 and min(heats) > 0
    return gamma, min(heats)


def score(err):
    return [np.mean(err**2) ** 0.5, max(abs(err)), int(sum(abs(err) < 10))]


def compare(key, panel):
    h, s = fields(key)
    sym = 0.5 * (s + s(1 - X))
    limits = [stability(key, h, p) for p in (s, sym)]
    rows = []
    for r in panel:
        if r["system"] != key:
            continue
        x = float(r["x"])
        obs = float(r["obs"])
        t, phase, dh = solve(key, x, h, s)
        assert abs(t - float(r["SP"])) < 1e-5 and phase.startswith(r["SP_phase"])
        ts, ps, _ = solve(key, x, h, sym)
        rows.append(
            dict(
                system=key,
                source=r["source"],
                id=r["target"],
                x=x,
                observed=obs,
                width=r["width"],
                TL=t,
                solid=phase,
                error=t - obs,
                TL_sym=ts,
                solid_sym=ps,
                error_sym=ts - obs,
                change=t - ts,
            )
        )
    t, i, dh = solve(key, 0.5, h, s)
    ts, ii, dhs = solve(key, 0.5, h, sym)
    assert i == ii
    assert abs((s - sym)(0.5)) < 1e-12 and abs((s - sym).deriv(2)(0.5)) < 1e-12
    ds = partial(s - sym, SALTS[key].index(i))(0.5)
    stats = dict(
        system=key,
        n=len(rows),
        solid=i,
        slope=s.deriv()(0.5),
        deltaS=ds,
        TL=t,
        TL_sym=ts,
        deltaT=t - ts,
        linear=-(ts**2) * ds / dhs,
        gamma_min=min(v[0] for v in limits),
        heat_min=min(v[1] for v in limits),
    )
    return rows, stats


def grouped(rows, group):
    result = []
    for k in dict.fromkeys(r[group] for r in rows):
        sample = [r for r in rows if r[group] == k]
        stats = dict(system=sample[0]["system"], group=k, n=len(sample))
        for suffix in ("", "_sym"):
            err = np.array([r["error" + suffix] for r in sample])
            rms, worst, passed = score(err)
            stats.update(
                {
                    "rms" + suffix: rms,
                    "worst" + suffix: worst,
                    "below10" + suffix: passed,
                }
            )
        # Exact tolerance to independent shifts of the reported temperatures.
        change = np.array([r["change"] for r in sample])
        loss = sum(r["error"] ** 2 - r["error_sym"] ** 2 for r in sample)
        norm = 2 * sum(abs(change))
        stats["tie_K"] = abs(loss) / norm if norm else None
        if norm:
            moved = math.copysign(stats["tie_K"], loss) * np.sign(change)
            assert (
                abs(
                    sum(
                        (r["error"] - d) ** 2 - (r["error_sym"] - d) ** 2
                        for r, d in zip(sample, moved, strict=True)
                    )
                )
                < 1e-6
            )
        result.append(stats)
    return result


def eutectic(key, h, s):
    """Simultaneous saturation, with pure terminal solids (SI Section S10)."""
    from scipy.optimize import root

    def residual(z):
        x, t = z
        return [
            fusion(salt, t)
            + partial(h, i)(x)
            + t * (R * math.log(frac) - partial(s, i)(x))
            for i, (salt, frac) in enumerate(zip(SALTS[key], [x, 1 - x]))
        ]

    solution = root(residual, (0.5, 880), tol=1e-11)
    x, t = solution.x
    assert solution.success and max(abs(v) for v in residual((x, t))) < 1e-7
    assert 0 < x < 1 and (744 if key == "NC-Cl" else 600) < t < 1300
    heat = h(x)
    for frac, salt in zip([x, 1 - x], SALTS[key]):
        a, b, c, e, f = REF[salt]
        heat += frac * (a - c * t**2 - e * t + 2 * f / t)
    assert heat > 0
    return x, t, heat


def eutectic_shift(key):
    h, s = fields(key)
    sym = (s + s(1 - X)) * 0.5
    x0, t0, q0 = eutectic(key, h, sym)
    x, t, q = eutectic(key, h, s)
    return dict(
        system=key,
        x_sym=x0,
        T_sym=t0,
        x=x,
        T=t,
        Q_sym=q0,
        Q=q,
        delta_e=(s - sym)(x0),
        initial=-(t0**2) * (s - sym)(x0) / q0,
        shift=t - t0,
    )


def main():
    (ROOT / "results").mkdir(exist_ok=True)
    panel = [r for r in read(PANEL) if r["how"] == "same"]
    assert len(panel) == len({r["target"] for r in panel}) == 101
    tables, summary, sources = [], [], []
    for key in SALTS:
        rows, stats = compare(key, panel)
        tables.extend(rows)
        summary.append({**stats, **grouped(rows, "system")[0]})
        sources.extend(grouped(rows, "source"))
    assert len(tables) == 101
    save("binary_liquidus", tables)
    save("binary_comparison", summary)
    save("binary_eutectics", [eutectic_shift(k) for k in SALTS])
    save("binary_sources", sources)
    heat = []
    h = fields("LK-F")[0]
    for r in read(DATA / "observations.csv"):
        x, t, obs, width = (float(r[k]) for k in ["x", "T", "H", "width"])
        err = h(x) - obs
        heat.append(
            dict(
                T=t,
                x=x,
                obs=obs,
                width=width,
                calc=h(x),
                error=err,
                within=int(abs(err) <= width),
            )
        )
    assert len(heat) == 25
    save("fluoride_heat", heat)


if __name__ == "__main__":
    main()
