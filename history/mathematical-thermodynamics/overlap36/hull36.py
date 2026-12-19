"""Necessary conditions on convex combinations of liquid Gibbs energies.

No weights are fitted. A single feasible test crystal bounds all mixtures
from below. The largest drive among the parents bounds them from above.
"""

import numpy as np
from scipy.optimize import brentq
import association36 as chemistry
import compatible36 as radial
import neighbor36 as neighbors
import volume36 as sites
from audit36 import DATA, LAWS, KEY
from ten36 import VALID
from combine36 import VOLS, NEIGHBORS
from ladder35 import read, save, R
from rubidium36 import mixed, drives


def members(q, t):
    """Compute chemical potentials in the same reference state."""
    s, a, x = q.s, q.a, np.array(q.x)
    c = LAWS["C1"](s, a, x, t)
    vols = {k: R * t * sites.shift(v, s, a, x)[0] for k, v in VOLS.items()}
    odd = {k: R * t * neighbors.change(v, s, a, x)[0] for k, v in NEIGHBORS.items()}
    rows = {j + k: c + odd[j] + vols[k] for j in odd for k in vols}
    rows.update({k: mixed(s, a, x, t, k, full=False)[0] for k in ("35", "SP", "S")})
    rows.update({k: LAWS[k](s, a, x, t) for k in ("C3", "Cinf")})
    rows["A3"] = c + chemistry.shift(chemistry.Cluster("one", "net", 1), s, a, x, t)[0]
    return rows


def limits(q, t, mu):
    # Every solid composition is a probability vector. Componentwise
    # minimum is an imaginary lower bound on every convex combination.
    def peak(v):
        return max((d, k) for k, d in drives(q.s, q.a, v, t).items())

    bounds = peak(np.min(mu, axis=0)), max(peak(v) for v in mu)
    return bounds


def fast(q, t, n):
    return np.array(list(members(q, t).values())[:n])


def detailed(i, n, ref):
    q = DATA[i]
    w = q.width if np.isfinite(q.width) else 0.0

    def hi(t):
        return limits(q, t, fast(q, t, n))[1][0]

    def lo(t):
        return max(drives(q.s, q.a, fast(q, t, n).min(0), t).values())

    def check(a):
        (lower_bound, solid) = max(
            (d, k)
            for k, d in drives(q.s, q.a, fast(q, q.t + a, n).min(0), q.t + a).items()
        )
        return hi(q.t - a), lower_bound, solid

    u, lower_bound, p = check(10)
    uw, lw, _ = check(10 + w) if w else (u, lower_bound, p)
    floor = 0.0
    outer = 0.0
    if ref.max() < 0:
        # The member with the highest liquidus touches the upper envelope.
        # Check the drive at the quoted limiting temperature independently.
        outer = hi(q.t + ref.max())
        assert abs(outer) < 0.001
        floor = -ref.max()
    elif ref.min() > 0 and lo(q.t) > 0:
        # Find a strong infeasibility witness at a single trial temperature.
        # No monotonicity of the minimum over members is needed.
        end = q.t + ref.min() + 1e-4
        assert lo(end) < 0
        root = brentq(lo, q.t, end, xtol=1e-9)
        floor = max(0.0, root - q.t - 1e-5)
        outer = lo(q.t + floor)
        assert outer > 0.0
    assert floor <= abs(ref).min() + 1e-5
    assert not (u < 0 and lower_bound > 0)
    fail = u < -1e-5 or lower_bound > 1e-5
    assert fail == (floor >= 10)
    return [
        n,
        i,
        KEY[i],
        q.s,
        q.a,
        q.source,
        q.t,
        q.width,
        ref.min(),
        ref.max(),
        floor,
        outer,
        u,
        lower_bound,
        p,
        int(fail),
        uw,
        lw,
        int(uw < -1e-5 or lw > 1e-5),
    ]


def response(q, t, libs):
    s, a, x = q.s, q.a, np.array(q.x)
    full = members(q, t)
    m = [np.array(list(full.values())[:12]), np.array(list(full.values()))]
    c = full["C1"]
    m.append(np.array([full["S"] + radial.potential(v, s, a, x)[0] for v in libs[0]]))
    m.append(
        np.array(
            [full[v.parent] + R * t * neighbors.change(v, s, a, x)[0] for v in libs[1]]
        )
    )
    m.append(np.array([c + R * t * sites.shift(v, s, a, x)[0] for v in libs[2]]))
    m.append(np.array([c + chemistry.shift(v, s, a, x, t)[0] for v in chemistry.LIB]))
    m.append(np.vstack(m[1:]))
    return m


def witness(libs):
    """One admissible K-Rb solid with a positive drive for every member."""
    from dataclasses import replace
    from dual36 import costs
    from scipy.special import xlogy

    q = DATA[524]
    assert q.s == "NKR" and q.a == "F"
    u = np.linspace(0.0, 1.0, 1001)
    entropy = xlogy(u, u) + xlogy(1 - u, 1 - u)
    out = []
    for dk, dn in [
        (0.0, 0.0),
        (0.0, -0.01),
        (0.0, 0.01),
        (-0.01, 0.0),
        (0.01, 0.0),
        (-0.005, 0.0),
        (0.005, 0.0),
        (-0.01, 0.01),
        (0.01, -0.01),
    ]:
        feed = replace(q, x=(0.21 + dn, 0.05 + dk, 0.74 - dn - dk))
        x = np.array(feed.x)
        for dt in (10.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0):
            t = q.t + dt
            z = response(feed, t, libs)[-1]
            p = z + costs(q.s, q.a, t)
            # Minimize a linear function over models at each solid composition.
            base = p[:, 1, None] * u + p[:, 2, None] * (1 - u) - R * t * entropy
            smallest = base.min(0)
            spread = np.ptp(z @ x)
            for omega in [2500.0, 5000.0]:
                drive = smallest - omega * u * (1 - u)
                j = int(drive.argmax())
                # A composition gate must supply the opposite directional
                # derivative of the weights along this particular solid ray.
                y = np.array([0.0, u[j], 1 - u[j]])
                direct = p @ y - omega * u[j] * (1 - u[j]) - R * t * entropy[j]
                assert abs(direct.min() - drive[j]) < 1e-8
                out.append(
                    [
                        *x,
                        dt,
                        t,
                        omega,
                        len(z),
                        u[j],
                        drive[j],
                        drive[-1],
                        drive[0],
                        spread,
                        2 * max(drive[j], 0) / spread,
                        int(drive[j] > 1.0e-5),
                    ]
                )
    save(
        "hull_solid",
        "Na K Rb delta T omega count yK min_drive pureK pureRb spread min_L1_slope excluded",
        out,
    )


def expanded():
    def valid(f, field):
        return {r["law"] for r in read(f) if float(r[field]) > 0}

    libs = []
    for lib, tab, col in [
        (radial.LIB, "selection_guards", "curvature"),
        (neighbors.LIB, "neighbor_scores", "stable"),
        (sites.LIB, "final_guard", "pass"),
    ]:
        selected = valid(tab, col)
        libs.append([v for v in lib if v.key in selected])
    assert [len(item) for item in libs] == [471, 375, 140]
    witness(libs)
    out = []
    for i in (751, 524, 523, 434, 8, 729, 108, 120):
        q = DATA[i]
        for dt in (-10.0, 10.0, -20.0, 20.0, -30.0, 30.0, -50.0, 50.0, -60.0, 60.0):
            t = q.t + dt
            m = response(q, t, libs)
            for k, z in zip(
                (
                    "combos",
                    "reported",
                    "compatibility",
                    "neighbor",
                    "overlap",
                    "chemical",
                    "union",
                ),
                m,
            ):
                (low, b), (high, h) = limits(q, t, z)
                out.append(
                    [
                        i,
                        KEY[i],
                        q.t,
                        dt,
                        t,
                        k,
                        len(z),
                        low,
                        b,
                        high,
                        h,
                        int(high < 0 if dt < 0 else low > 0),
                    ]
                )
    save(
        "hull_mechanisms",
        "id key T delta trial family count lower cold_solid upper hot_solid excluded",
        out,
    )


def main():
    from recheck36 import errors

    err = errors()[0]
    for r in read("combo_points"):
        err.setdefault(r["law"], np.full(len(DATA), np.nan))[int(r["id"])] = float(
            r["error"]
        )
    keys = list(members(DATA[751], 900.0))
    assert len(keys) == 18 and set(keys) == set(err)
    tables = []
    groups = []
    for n in (12, 18):
        raw = [
            detailed(i, n, np.array([err[k][i] for k in keys[:n]]))
            for i in np.flatnonzero(VALID)
        ]
        tables += raw
        for g in ("all", "F", "Cl", "binary", "larger", "width", "no751", "without4"):
            pool = [
                r
                for r in raw
                if {
                    "all": True,
                    "F": r[4] == "F",
                    "Cl": r[4] == "Cl",
                    "binary": len(r[3]) == 2,
                    "larger": len(r[3]) > 2,
                    "width": np.isfinite(r[7]),
                    "no751": r[1] != 751,
                    "without4": r[1] not in [751, 522, 523, 524],
                }[g]
            ]
            f = np.array([q[10] for q in pool])
            eq = np.sqrt(
                np.mean(
                    [
                        np.mean([q[10] ** 2 for q in pool if q[2] == k])
                        for k in sorted({q[2] for q in pool})
                    ]
                )
            )
            groups.append(
                [
                    n,
                    g,
                    len(f),
                    eq,
                    np.sqrt(np.mean(f**2)),
                    max(f),
                    pool[np.argmax(f)][1],
                    sum(q[12] < -1e-5 for q in pool),
                    sum(q[13] > 1e-5 for q in pool),
                    sum(q[15] for q in pool),
                    sum(q[18] for q in pool),
                ]
            )
    save(
        "hull_points",
        "choices id key s a source T width min_error max_error floor drive_check upper_at_minus10 lower_at_plus10 phase excluded upper_after_width lower_after_width excluded_after_width",
        tables,
    )
    save(
        "hull_groups",
        "choices group n equal_floor rms_floor worst_floor worst_id low high excluded after_width",
        groups,
    )
    expanded()


if __name__ == "__main__":
    main()
