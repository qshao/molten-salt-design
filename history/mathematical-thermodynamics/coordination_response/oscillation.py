"""Heat-capacity range imposed by matching endpoint enthalpy strips.

All minimizations here are over consequences of measured intervals,
with each inherited free energy kept fixed. No model coefficients are fitted.
"""

from dataclasses import dataclass
from itertools import combinations

import numpy as np

from intervals import POS, allowed, system, save, roots, evalpoly
from probe import data, scenarios
from sharing import thermal
from response import PURE_CP


@dataclass
class End:
    t: float
    g: float
    h: float
    strips: object
    segments: list

    def minimum(self, x, m, n):
        """Minimize m * G(x) + n * H(x) for this endpoint exactly up to roundoff.

        Choose the active bound on B. All pieces are quadratics
        divided by the same positive squared linear denominator.
        """
        if not 0 < x < 1:
            raise ValueError("Interior x required")
        d = 2 * x - 1
        bounds = self.strips.low_B if n * d >= 0 else self.strips.high_B
        p = (m * self.g + n * self.h) * np.array([1.0, -d, 0.0]) + n * d * bounds
        i, j = np.triu_indices(len(p), 1)
        a = roots(p[i] - p[j])
        den = 2 * p[:, 2] + d * p[:, 1]
        take = den != 0
        stat = -(p[take, 1] + 2 * d * p[take, 0]) / den[take]
        cand = np.r_[np.ravel(self.segments), stat, a]
        mask = np.zeros_like(cand, dtype=bool)
        for lower_edge, u in self.segments:
            mask |= (lower_edge <= cand) & (cand <= u)
        z = cand[mask]
        return (4 * x * (1 - x) * evalpoly(p, z[:, None]).max(axis=1) / (1 - z * d) ** 2).min()


def pack(scale=1.0, domain=POS):
    ids, params = scenarios()
    cases = [[] for _ in ids]
    for t, x, y, b in data():
        g, h = thermal(t, 1.0, "contact", params)[:2]
        for k, (f, u) in enumerate(zip(g.ravel(), h.ravel())):
            q = system(x, y, b, scale, H=u)
            sets = allowed(q.constraints, domain)
            if sets:
                cases[k].append(End(t, f, u, q, sets))
    return [(idx, z) for idx, z in zip(ids, cases) if len(z) == 3]


def kernels(t, s):
    """Two normalized kernels on [t,s] and their total variation distance."""
    if s <= t:
        raise ValueError("Expected increasing temperatures")
    r = np.log(s / t)
    w = 1 / t - 1 / s
    a = r - t * w
    b = s * w - r
    mid = (s - t) / r
    tv = (np.log(mid / t) - (mid - t) / s) / a - ((mid - t) / t - np.log(mid / t)) / b
    # W_1 is also a bound per unit maximum derivative of Cp.
    dt1 = ((s - t) - (s**2 - t**2) / (2 * s)) / a
    dt2 = ((s**2 - t**2) / (2 * t) - (s - t)) / b
    return w, a, b, mid, tv, dt2 - dt1


def moment(x, lo, hi, c, d):
    """Lowest value of c <Cp>_early + d <Cp>_late, both kernels normalized."""
    w, a, b, *_ = kernels(lo.t, hi.t)
    m = c / a - d / b
    return lo.minimum(x, m / lo.t, -c * w / a) + hi.minimum(x, -m / hi.t, d * w / b)


def bounds(x, lo, hi):
    w, a, b, mid, tv, diff = kernels(lo.t, hi.t)
    first = moment(x, lo, hi, 1, 0)
    last = -moment(x, lo, hi, 0, -1)
    first_top = -moment(x, lo, hi, -1, 0)
    last_bottom = moment(x, lo, hi, 0, 1)
    early = moment(x, lo, hi, 1, -1)
    late = moment(x, lo, hi, -1, 1)
    delta = max(0.0, early, late)
    cp = x * PURE_CP[0] + (1 - x) * PURE_CP[2]
    return [
        first,
        first_top,
        last_bottom,
        last,
        early,
        late,
        delta / tv,
        delta / diff,
        cp + max(first, last_bottom),
        cp + min(first_top, last),
    ]


def run():
    rows = []
    cases = pack()
    for ids, ends in cases:
        for lo, hi in combinations(ends, 2):
            for x in np.arange(1, 20) / 20:
                rows.append([*ids, lo.t, hi.t, x, *bounds(x, lo, hi)])
    save(
        "oscillation",
        "i j t s xLi E_low E_high L_low L_high E_minus_L_low L_minus_E_low range_lower abs_rate_lower peak_total_lower trough_total_upper",
        rows,
    )
    summary = []
    for scale in (1.0, 1.01, 1.025, 1.05, 1.075, 1.10, 1.25):
        cases = pack(scale)
        for x in (0.25, 0.75, 0.8):
            result = np.array([bounds(x, ends[0], ends[2]) for ids, ends in cases])
            summary.append(
                [
                    scale,
                    x,
                    len(cases),
                    min(result[:, 6]),
                    min(result[:, 7]),
                    min(result[:, 8]),
                    max(result[:, 9]),
                    sum(result[:, 6] > 20.0),
                ]
            )
    save(
        "oscillation_stress",
        "scale xLi cases min_range_lower min_rate_lower min_peak_total_lower max_trough_total_upper N_lower_gt_20",
        summary,
    )


if __name__ == "__main__":
    run()
