"""Thermodynamic bounds on log-weight response, without fitting coordination levels."""

from itertools import combinations, product

import numpy as np

from probe import FLINAK, R, A, data, LI_K, scenarios
from sharing import thermal
from intervals import POS, system, allowed, save

# y coordinates from top of the full 1699x1293 raster of Guo et al. Fig 6.
# Each vector starts at the bottom of the graph, first bin is the smallest CN.
EDGES = (
    (3, [1201, 1148, 243, 123]),
    (3, [1201, 1159, 942, 597, 297, 123]),
    (5, [1201, 1143, 918, 432, 243, 171, 123]),
)
LABELS = FLINAK.labels
PURE_CP = np.array([64.183, 72.989, 71.965])
ETA = FLINAK.exponent


def hist(start, edges):
    n = np.arange(start, start + len(edges) - 1)
    p = -np.diff(edges) / (edges[0] - edges[-1])
    mean = p @ n
    sd = np.sqrt(p @ (n - mean) ** 2)
    return n, p, mean, sd


def moments():
    """Delta y +/- 2 px at each edge gives a digitization stress test."""
    rows = []
    bins = []
    for name, (n, edges) in zip(LABELS, EDGES):
        values, p, z, sd = hist(n, edges)
        for v, w, u, lower_edge in zip(values, p, edges[1:], edges[:-1]):
            bins.append([name, v, u, lower_edge, w])
        stress = [hist(n, edges + np.array(dy))[2:] for dy in product((-2, 2), repeat=len(edges))]
        cv = [b / a for a, b in stress]
        rows.append([name, z, sd, sd / z, min(cv), max(cv)])
    save("histogram", "salt n y_top y_bottom fraction", bins)
    save("moments", "salt mean sd cv cv_low_vertex cv_high_vertex", rows)
    return np.array([r[1:] for r in rows]).T


def cv_bound(lo, hi):
    """Largest possible coefficient of variation on [lo,hi], lo > 0."""
    return (hi - lo) / (2 * np.sqrt(lo * hi))


def budgets():
    z, sd, cv, _, cv_hi = moments()
    table = np.array([4.0, 5.4, 6.4])
    n = np.array([3.0, 4.0, 4.0])
    tests = {
        "Guo_bars": cv,
        "bars_high_vertex": cv_hi,
        "bars_SD_table_mean": sd / table,
        "doubled_bars_CV": 2 * cv,
        "one_ligand": cv_bound(n, n + 1),
        "bars_support_only": cv_bound(np.array([3.0, 3.0, 5.0]), np.array([5.0, 7.0, 10.0])),
    }
    return tests


def individual(cv):
    return ETA * cv * np.sqrt(PURE_CP / R) / 2


def speed(cv, i=0, j=2):
    """Bound on |d atanh(a_ij)/d ln T| using independent-site budgets."""
    return individual(cv)[[i, j]].sum()


def pair_witness():
    t, x, y, b = next(data())
    q = system(x, y, b)
    i, j = np.triu_indices(len(x), 1)
    k = q.low_B[:, 0].argmax()
    # Positive coefficients of this particular inequality suffice for all a>=0.
    p = q.low_B[k]
    assert (p > 0).all()
    g = -LI_K.values(t)[0]
    return x[i[k]], x[j[k]], p, g


def required_cost():
    xs, xr, p, g = pair_witness()
    rows = []
    for a in (0.0, 0.05, A, 0.1, 0.12):
        B = np.polynomial.polynomial.polyval(a, p)
        rows.append([xs, xr, *p, a, B, B / g / (1 - a * a)])
    save("witness", "x_high x_low b0 b1 b2 b3 a B_min atanh_slope_min", rows)


def heat_bounds(tests):
    rows = []
    for name, cv in tests.items():
        for i, j in combinations(range(3), 2):
            m = speed(cv, i, j)
            rows.append([name, LABELS[i], LABELS[j], cv[i], cv[j], m, m * np.log(1360 / 1121)])
    save("speed", "case i j CV_i CV_j max_atanh_slope max_atanh_change", rows)
    # Unrestricted split of species heat budgets subject to
    # x_i C_i + x_j C_j <= C_total. Also valid for a log-CN contrast
    # with zero cross-ion covariance and a many-site heat fluctuation.
    rows = []
    *_, p, g = pair_witness()
    for name, cv in tests.items():
        for a in (0.0, 0.05, A):
            required = np.polynomial.polynomial.polyval(a, p) / g / (1 - a * a)
            bound = speed(cv)
            den = ETA**2 / 4 * (cv[0] ** 2 / 0.5 + cv[2] ** 2 / 0.5)
            min_cp = required**2 * R / den
            actual = PURE_CP[[0, 2]].mean() + LI_K.values(1121)[2]
            rows.append(
                [
                    name,
                    a,
                    required,
                    bound,
                    (required / bound) ** 2,
                    min_cp,
                    actual,
                    min_cp / actual,
                    required * np.sqrt(R / actual / den) * ETA,
                ]
            )
    save(
        "heat_cost",
        "case a required_speed separate_speed separate_cp_factor min_Cp_equimolar nominal_Cp susceptibility_factor min_eta_at_nominal_Cp",
        rows,
    )


def reachable(speed_cap, include_negative=False, scale=1.0):
    """Minimum adjacent log-temperature speeds imposed by value sets alone.

    This is a lower bound. For each consecutive interval the endpoints can
    be chosen separately, and measured endpoint derivatives are ignored.
    """
    ids, pars = scenarios()
    domain = (-1.0, 1.0) if include_negative else POS
    levels = []
    fs = []
    tvals = []
    for t, x, y, b in data():
        fg, h = thermal(t, 1.0, "contact", pars)[:2]
        tvals.append(t)
        fs.append(abs(fg.ravel()))
        levels.append([system(x, y, b, scale, H=hh) for hh in h.ravel()])
    rows = []
    for k, idx in enumerate(ids):
        qs = [level[k] for level in levels]
        sets = [allowed(q.constraints, domain) for q in qs]
        if not all(sets):
            continue

        def trim(z):
            return np.arctanh(np.clip(z, -1 + 1e-15, 1 - 1e-15))

        def gap(left, right):
            return min(
                max(0.0, trim(u) - trim(h), trim(lower_edge) - trim(v))
                for lower_edge, h in left
                for u, v in right
            )

        lower = [
            gap(sets[i], sets[j]) / np.log(tvals[j] / tvals[i])
            for i, j in combinations(range(3), 2)
        ]
        # Local speed cap gives additional *quadratic* constraints in a.
        constrained = []
        for q, g in zip(qs, fs):
            cap = speed_cap * g[k] * np.array([1.0, 0.0, -1.0])
            r = np.vstack([q.constraints, q.low_B - cap, -q.high_B - cap])
            constrained.append(allowed(r, domain))
        valid = bool(all(constrained))
        if valid:
            prev = constrained[0]
            for t0, t1, nxt in zip(tvals, tvals[1:], constrained[1:]):
                d = speed_cap * np.log(t1 / t0)
                prev = [
                    (max(lower_edge, u - d), min(h, v + d))
                    for lower_edge, h in np.arctanh(nxt)
                    for u, v in np.arctanh(prev)
                    if max(lower_edge, u - d) <= min(h, v + d)
                ]
                if not prev:
                    valid = False
                    break
                prev = np.tanh(prev)
        rows.append([*idx, *lower, max(lower), speed_cap, int(all(constrained)), int(valid)])
    return rows


def run():
    tests = budgets()
    required_cost()
    heat_bounds(tests)
    rows = []
    summary = []
    for name in ("Guo_bars", "doubled_bars_CV", "bars_support_only"):
        for scale in (1.0, 1.1, 1.25, 1.5, 2.0):
            result = reachable(speed(tests[name]), scale=scale)
            rows.extend([[name, scale, *r] for r in result])
            summary.append(
                [name, scale, len(result), sum(r[-2] for r in result), sum(r[-1] for r in result)]
            )
    save("paths", "case scale i j v12 v13 v23 lower_speed speed_cap local_speed_ok path_ok", rows)
    save("path_counts", "case scale values_ok local_speed_ok path_ok", summary)


if __name__ == "__main__":
    run()
