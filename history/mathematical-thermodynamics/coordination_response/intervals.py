"""Continuous envelope calculations for the local value a and its log-thermal derivative.

After multiplying through by positive denominators, each data point supplies
two quadratic polynomials in a, either for B at fixed H or for C=B-aH if H is free.
"""

from dataclasses import dataclass
import csv
import numpy as np

from probe import data, LI_K, A, HERE, scenarios
from sharing import thermal

OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
FULL = (-1.0, 1.0)  # conservative closed extension
POS = (0.0, 1.0)
STRUCT = (0.05, 0.16)
DOMAINS = {"full": FULL, "positive": POS, "illustrative": STRUCT, "constant_a_value": (A, A)}


def save(name, fields, rows):
    with (OUT / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields.split())
        for r in rows:
            assert len(r) == len(fields.split()), (fields, r)
            w.writerow(r)


def evalpoly(p, x):
    v = 0.0
    for k in reversed(range(p.shape[-1])):
        v = v * x + p[..., k]
    return v


def roots(p):
    """All finite real roots of a collection of quadratics, including linear limits."""
    c, b, a = np.asarray(p).reshape(-1, 3).T
    r = (a == 0) & (b != 0)
    out = -c[r] / b[r]
    valid = (a != 0) & (b * b >= 4 * a * c)
    a, b, c = a[valid], b[valid], c[valid]
    q = -0.5 * (b + np.copysign(np.sqrt(np.maximum(b * b - 4 * a * c, 0.0)), b))
    ok = q != 0
    return np.r_[out, q / a, c[ok] / q[ok]]


def allowed(conditions, domain):
    """All intervals satisfying every condition <= 0, up to numerical tolerance."""
    left, right = domain
    if left > right:
        return []
    p = np.atleast_2d(conditions).astype(float)
    p = p / np.maximum(np.abs(p).max(axis=1, keepdims=True), 1.0)

    def ok(x):
        return (evalpoly(p, x[:, None]) <= 1e-11).all(axis=1)

    if left == right:
        return [domain] if ok(np.array([left]))[0] else []
    # Refine by intersecting one quadratic sublevel set at a time.
    intervals = [domain]
    for c, b, a in p:
        if a == 0:
            if b == 0:
                if c > 1e-11:
                    return []
                continue
            parts = [(-np.inf, -c / b)] if b > 0 else [(-c / b, np.inf)]
        else:
            d = b * b - 4 * a * c
            if d < 0:
                if a > 0:
                    return []
                continue
            q = -0.5 * (b + np.copysign(np.sqrt(d), b))
            r, s = sorted([q / a, c / q if q else 0.0])
            parts = [(r, s)] if a > 0 else [(-np.inf, r), (s, np.inf)]
        new = []
        for lower_edge, h in intervals:
            for u, v in parts:
                lower, upper = max(lower_edge, u), min(h, v)
                if lower <= upper:
                    new.append((lower, upper))
        intervals = new
        if not intervals:
            break
    return sorted(intervals)


def extrema(p, intervals, maximum=False):
    """Minimum of the upper envelope, or maximum of the lower envelope."""
    if maximum:
        return -extrema(-p, intervals)
    if not intervals:
        return np.nan
    i, j = np.triu_indices(len(p), 1)
    if p.shape[1] == 3:
        crit = roots(p[i] - p[j])
        v = p[:, 2] != 0
        stat = -p[v, 1] / (2 * p[v, 2])
    else:
        stat = roots(p[:, 1:] * [1, 2, 3])
        # Each crossing of two cubic bounds can change the active pair.
        pairs = [np.roots(q[::-1]) for q in p[i] - p[j]]
        crit = [z.real for group in pairs for z in group if abs(z.imag) < 1e-8]
    candidates = np.r_[np.array(intervals).ravel(), crit, stat]
    mask = np.zeros_like(candidates, dtype=bool)
    for lower_edge, h in intervals:
        mask |= (candidates >= lower_edge) & (candidates <= h)
    return evalpoly(p, candidates[mask, None]).max(axis=1).min()


@dataclass
class Feasible:
    constraints: np.ndarray
    low_H: np.ndarray
    high_H: np.ndarray
    low_B: np.ndarray
    high_B: np.ndarray

    def summary(self, domain):
        seg = allowed(self.constraints, domain)
        if not seg:
            return None
        return (
            len(seg),
            seg[0][0],
            seg[-1][1],
            extrema(self.low_H, seg),
            extrema(self.high_H, seg, True),
            extrema(self.low_B, seg),
            extrema(self.high_B, seg, True),
        )


def system(x, y, b, scale=1.0, H=None):
    d = 2 * x - 1
    rho = 4 * x * (1 - x)
    if len(x) < 2 or len(set(x)) != len(x) or np.any(rho <= 0) or np.any(b <= 0):
        raise ValueError("Need two or more distinct interior fractions and positive bars")
    low = ((y - scale * b) / rho)[:, None] * np.array([np.ones_like(d), -2 * d, d * d]).T
    high = ((y + scale * b) / rho)[:, None] * np.array([np.ones_like(d), -2 * d, d * d]).T
    if H is not None:
        # bounds for B from a fixed H
        if np.any(d == 0):
            raise ValueError("Check exactly equimolar values separately")
        p = H * np.array([np.ones_like(d), -d, np.zeros_like(d)]).T
        lower_edge = np.where((d > 0)[:, None], low - p, high - p) / d[:, None]
        r = np.where((d > 0)[:, None], high - p, low - p) / d[:, None]
        cond = (lower_edge[:, None, :] - r[None, :, :]).reshape(-1, 3)
        h = np.array([[H, 0.0, 0.0]])
        return Feasible(cond, h, h, lower_edge, r)
    # l_i <= H + d_i C <= u_i, C=B-aH. Pairwise intersections give all projections.
    i, j = np.triu_indices(len(d), 1)
    neg = d[i] > d[j]
    i, j = np.where(neg, j, i), np.where(neg, i, j)
    den = (d[j] - d[i])[:, None]
    lo = (low[j] - high[i]) / den
    hi = (high[j] - low[i]) / den
    cond = (lo[:, None, :] - hi[None, :, :]).reshape(-1, 3)

    def project(k, w):
        return (
            np.maximum(k, 0) * low[i]
            + np.minimum(k, 0) * high[i]
            + np.maximum(w, 0) * low[j]
            + np.minimum(w, 0) * high[j]
        )

    hmin = project(d[j, None] / den, -d[i, None] / den)
    hmax = -project(-d[j, None] / den, d[i, None] / den)

    # B bounds are cubic: project only the constant plus a*H via a polynomial shift.
    # Multipliers for i,j have fixed signs throughout |a| <= 1.
    def bpoly(i_terms, j_terms):
        g = (j_terms - i_terms) / den
        h = (i_terms * d[j, None] - j_terms * d[i, None]) / den
        return np.c_[g, np.zeros(len(g))] + np.c_[np.zeros(len(g)), h]

    return Feasible(cond, hmin, hmax, bpoly(high[i], low[j]), bpoly(low[i], high[j]))


def threshold(x, y, b, H, domain):
    lo, hi = 0.0, 3.0

    def ok(s):
        return bool(allowed(system(x, y, b, s, H).constraints, domain))

    while not ok(hi):
        hi *= 2
    for _ in range(45):
        mid = (lo + hi) / 2
        if ok(mid):
            hi = mid
        else:
            lo = mid
    return hi


def run():
    tables = []
    fixed = []
    counts = []
    sections = []
    ids, pars = scenarios()
    joint = {key: np.ones(len(ids), dtype=bool) for key in DOMAINS}
    for t, x, y, b in data():
        G, H, C = LI_K.values(t)
        q = system(x, y, b)
        z = system(x, y, b, H=H)
        hg = thermal(t, 1.0, "contact", pars)[1].ravel()
        grid = [system(x, y, b, H=h) for h in hg]
        for name, domain in DOMAINS.items():
            v = q.summary(domain)
            if v:
                tables.append([t, name, *v, v[-2] / (-G), v[-1] / (-G)])
            ss = allowed(z.constraints, domain)
            fixed.append(
                [
                    t,
                    name,
                    H,
                    -G,
                    threshold(x, y, b, H, domain),
                    len(ss),
                    ";".join(f"{a:.12g},{b:.12g}" for a, b in ss),
                ]
            )
            cases = [allowed(r.constraints, domain) for r in grid]
            for (i, j), h, cells in zip(ids, hg, cases):
                sections.append(
                    [t, name, i, j, h, len(cells), ";".join(f"{a:.12g},{b:.12g}" for a, b in cells)]
                )
            counts.append([t, name, len(grid), sum(map(bool, cases))])
            joint[name] &= np.array(list(map(bool, cases)))
    for name, vec in joint.items():
        counts.append(["all", name, len(ids), int(sum(vec))])
    save(
        "relaxed",
        "T range components a_min a_max H_min H_max B_min B_max log_slope_min log_slope_max",
        tables,
    )
    save("central_limits", "T range H minus_G min_scale components intervals", fixed)
    save("fixed_grid", "T range i j H components intervals", sections)
    save("counts", "T range total feasible", counts)


if __name__ == "__main__":
    run()
