"""Separate transfer information from the effect of prescribing one heat curve.

All examples omit B11. Equilibrium checks integrate the constructed functions
separately from the linear optimization. Continuous bounds use necessary
constraints and the dual integral calculation in properties.Family.
"""

from functools import lru_cache
import numpy as np
from scipy.optimize import brentq, linprog
from scipy.sparse import block_diag, hstack, csr_matrix, vstack
from .thermo import D, J, R, fusion, iv
from .properties import Family, Form, field, drops
from .kernels import piecewise
from .scenarios import Example, gas
from .decisions import interval
from .data import observations

train = {k: vals for k, vals in observations().items() if k != "B11"}


def transfer_examples(mode, limit, mesh, *, early=2, first_x=None):
    f = Family(
        mode,
        limit=limit,
        mesh=mesh,
        train=train,
        onset=interval(train, early) if early is not None else None,
        first_x=first_x,
        probe=".5824",
    )
    c = f.dr(".4", 0, 830)
    examples = []
    for sign in (-1, 1):
        kw = f.constraints(stable=True)
        if limit == 24 or early is None:
            # Leave room for numerical roundoff near the transfer bounds.
            kw["b_ub"] = kw["b_ub"] - 1e-7
        sol = linprog(-f.vector(c.times(sign)), **kw)
        assert sol.success
        e = Example(f, sol.x)
        r = e.check(train)
        err = r["final_max"]
        assert err < 2 and e.drive(0.4, 830)[1] < 0
        if early is not None:
            assert r["early_max"] < float(early)
            err = max(err, r["early_max"])

        mu = 830 * gas * e.drive(0.4, 830)[0]
        examples.append(
            dict(
                limit=limit,
                mode=mode,
                mesh=mesh,
                sign=sign,
                mu=mu,
                TL=e.liquidus(0.4),
                max_event_error=err,
                rms=r["final_rms"],
                grid=list(map(str, f.grid)),
                values=sol.x.tolist(),
            )
        )
    return examples


def transfer_bounds(mode, limit, *, early=2, first_x=None):
    """Enclose the two driving-force extremes, checking each invariant bracket anew."""
    f = Family(mode, limit=limit, mesh=200, train=train, first_x=first_x)
    if early is not None:
        bracket = (".58", ".586")
        if mode == "shared" and limit == 12:
            bracket = (".5822", ".5832") if early == 2 else (".5818", ".5835")
        f.constrain_invariant(*bracket, interval(train, early)[1])
    lo, hi = f.bounds(f.dr(".4", 0, 830))
    return float((lo * J(830 * R)).a), float((hi * J(830 * R)).b)


def featured(case):
    assert case["case"] == "original" and case["mesh"] == 200
    fam = Family("shared", mesh=200, train=train, onset=interval(train), probe=".5824")
    assert case["grid"] == list(map(str, fam.grid))
    a, b = np.array(case["pair"], float)
    assert np.array_equal(a[fam.m :], b[fam.m :])
    return fam, a, b


def transfer_residuals(e, first_x=None):
    res = []
    for x, y, u, p, q in drops("shared", first_x):
        h = e.properties(float(x))[0] @ np.array([1 - float(x), float(x)])
        delta = h - float(y) + e.v[-2] * float(p) + e.v[-1] * float(q)
        res.append((float(x), float(u), delta, delta / float(u)))
    return res


def transfer_contrast(example):
    """Middle molar enthalpy minus linear interpolation of the outer two (J/mol)."""
    xs = [float(r[0]) for r in drops("shared", example.f.first_x)]
    h = [example.properties(x)[0] @ [1 - x, x] for x in xs]
    return h[1] - np.interp(xs[1], xs[::2], h[::2])


def transfer_sensitivity(limit, early=2, first_x=None):
    """Vary one experimental assumption, preserving the thirteen retained feeds."""
    pairs = []
    for mode in ("free", "shared"):
        options = dict(early=early, first_x=first_x if mode == "shared" else None)
        lo, hi = transfer_bounds(mode, limit, **options)
        a, b = transfer_examples(mode, limit, 400, **options)
        assert lo < a["mu"] < 0 < b["mu"] < hi
        pairs.append((lo, a["mu"], b["mu"], hi))
    (l0, a0, b0, h0), (l1, a1, b1, h1) = pairs
    return dict(
        limit=limit,
        early_K=early if early is not None else "omitted",
        first_x=first_x or "250/999",
        thermal_inner=b0 - a0,
        thermal_outer=h0 - l0,
        combined_inner=b1 - a1,
        combined_outer=h1 - l1,
        percent_low=100 * (1 - (h1 - l1) / (b0 - a0)),
        percent_high=100 * (1 - (b1 - a1) / (h0 - l0)),
        upper_fall_min=max(0, b0 - h1),
        upper_fall_max=h0 - b1,
        lower_rise_min=max(0, l1 - a0),
        lower_rise_max=a1 - l0,
    )


def local_rows(fam):
    x = D(".4")
    coef = fam.vector(field(0, x, 0))
    s = (1 - float(x)) * coef + float(x) * fam.vector(field(0, x, 1))
    curv = np.zeros(fam.size)
    curv[0] = 1
    curv[1 : fam.m] = np.diff(np.minimum(np.array(fam.grid, float), float(x)))
    return coef, s, curv


def same_curve(case):
    fam, a, b = featured(case)
    coef, s, curv = local_rows(fam)
    rows = []
    kw = fam.constraints(stable=True)
    kw["bounds"][fam.m :] = [(z, z) for z in a[fam.m :]]
    for name, eq in [("H", []), ("HS", [s]), ("HSk", [s, curv])]:
        opts = kw.copy()
        if eq:
            opts.update(A_eq=np.array(eq), b_eq=np.array(eq) @ a)

        for sign in [1, -1]:
            sol = linprog(sign * coef, **opts)
            assert sol.success, sol.message
            v = sol.x
            assert np.array_equal(v[fam.m :], a[fam.m :])
            for row in eq:
                assert abs(row @ (v - a)) < 1e-10
            e = Example(fam, v)
            check = e.check(train)
            assert max(check["final_max"], check["early_max"]) < 2
            t = e.liquidus(0.4)
            assert e.drive(0.4, t)[1] < 0
            rows.append(
                dict(
                    fixed=name,
                    sign=-sign,
                    TL=t,
                    mu=830 * gas * e.drive(0.4, 830)[0],
                    max_final=check["final_max"],
                    max_arrest=check["early_max"],
                    values=v.tolist(),
                )
            )

    return rows


def same_curve_bounds(case):
    v = case["pair"][0]
    grid = case["grid"]
    m = len(grid)
    assert v[m:] == case["pair"][1][m:]

    def partial(start, lower):
        return lru_cache(None)(
            piecewise(
                dict(knots=grid, start=v[start], slopes=v[start + 1 : start + m]),
                limit=D(12),
                floor=lower,
            )
        )

    h = partial(m, 0)
    f = partial(0, -4)

    x = D(".4")

    def drive(y, t, s=0):
        return field(0, y, s) + Form(
            fusion(s, J(t)) / J(R * t)
            + iv.log(J(y if s else 1 - y))
            + J(1000 * h(s, y) / t)
        )

    def bound(fixS, mesh):
        # One free field. Replace the default constraints with the exact fixed-enthalpy drives.
        model = Family("fixed", limit=12, mesh=mesh, train=train)
        model.rows = []
        for label, (y, t) in train.items():
            s = model.primary[label]
            model.rows += [drive(y, t + 2, s), drive(y, t - 2, s).times(-1)]
        if fixS:
            s = (
                field(0, x, 0).times(1 - x)
                + field(0, x, 1).times(x)
                + Form(-J((1 - x) * f(0, x) + x * f(1, x)))
            )
            # Allow a small tolerance to cover the numerical matching of the two entropies.
            slack = Form(-J(D("1e-9")))
            model.rows += [s + slack, s.times(-1) + slack]
        model.A = np.array([model.vector(r) for r in model.rows])
        model.b = np.array([-float(r.const.mid) for r in model.rows])
        target = field(0, x, 0)
        bounds = model.bounds(target)

        # Bound the KCl saturation root. Reduced drive decreases strictly by positive dissolution enthalpy.
        def at(t, i):
            return bounds[i] + drive(x, t).const

        def root(i):
            l, r = D(800), D(850)
            for _ in range(20):
                mid = (l + r) / 2
                v = at(mid, i)
                if v > 0:
                    l = mid
                else:
                    assert v < 0
                    r = mid
            assert at(l, i) > 0 and at(r, i) < 0
            return l if i == 0 else r

        tl, tu = root(0), root(1)
        return dict(
            mesh=mesh, fixS=fixS, lo=float(tl), hi=float(tu), width=float(tu - tl)
        )

    return [bound(flag, mesh) for mesh in (100, 200, 400) for flag in (False, True)]


def interior(mesh, mag=55):
    f = Family("shared", mesh=mesh, train=train, onset=interval(train), probe=".5824")
    kw = f.constraints(stable=True)
    kw["bounds"][-2:] = [(-0.13, -0.13), (-0.19, -0.19)]
    z = 0.4
    m, n = f.m, f.size
    _, s, k = local_rows(f)
    share = np.vstack([np.eye(n)[m:-2], s, k])
    eq = csr_matrix(np.c_[share, -share, np.zeros(len(share))])
    a = kw["A_ub"]
    b = kw["b_ub"]
    specs = drops("shared")
    margin = np.zeros(len(b))
    for j, (x, y, u, p, q) in enumerate(specs):
        i = 3 * len(train) + 2 * j
        assert np.allclose(a[i], -a[i + 1])
        assert abs(b[i] + b[i + 1] + 2e-8 - 2 * float(u) / (1000 * gas)) < 1e-12
        margin[i : i + 2] = float(u) / (1000 * gas)
    ab = hstack(
        [block_diag([csr_matrix(a), csr_matrix(a)]), np.tile(margin, 2)[:, None]]
    )
    drive = f.dr(".4", 0, 830)
    c = f.vector(drive)
    delta = float(drive.const.mid)

    ab = vstack(
        [
            ab,
            csr_matrix(
                np.array([np.r_[c, np.zeros(n + 1)], np.r_[np.zeros(n), -c, 0]])
            ),
        ]
    )
    rhs = np.r_[
        b,
        b,
        -delta - (mag + 1e-4) / (830 * gas),
        delta - (mag + 1e-4) / (830 * gas),
    ]
    result = linprog(
        np.r_[np.zeros(2 * n), -1],
        A_ub=ab,
        b_ub=rhs,
        A_eq=eq,
        b_eq=np.zeros(len(share)),
        bounds=kw["bounds"] * 2 + [(0, 1)],
        options=kw["options"],
    )
    assert result.success, result.message
    v1, v2 = result.x[:-1].reshape(2, n)
    assert np.max(np.abs(share @ (v1 - v2))) < 1e-8
    v2[m:] = v1[m:]
    solutions = []
    for sign, v in [(-1, v1), (1, v2)]:
        ex = Example(f, v)
        tests = ex.check(train)
        dr = 830 * gas * ex.drive(z, 830)[0]
        assert sign * dr >= mag and tests["early_max"] < 2 and tests["final_max"] < 2

        ratio = max(abs(r[-1]) for r in transfer_residuals(ex))
        assert ratio <= 1 - result.x[-1] + 1e-8
        solutions.append(
            dict(
                mesh=mesh,
                sign=sign,
                TL=ex.liquidus(z),
                mu=dr,
                ratio=ratio,
                max_event_error=max(tests["early_max"], tests["final_max"]),
                values=v.tolist(),
                grid=list(map(str, f.grid)),
            )
        )
    return solutions


def diagnostics(case):
    family, a, b = featured(case)
    rows = []
    for name, v in zip("AB", (a, b)):
        e = Example(family, v)
        check = e.check(train)
        assert check["early_max"] < 2
        err = np.array([e.liquidus(float(x)) - float(t) for x, t in train.values()])
        mu = 830 * gas * e.drive(0.4, 830)
        x_edge = brentq(lambda z: e.drive(z, 828.15)[0], 0.35, 0.45)
        rows.append(
            dict(
                model=name,
                edge=x_edge,
                K=mu[0],
                Li=mu[1],
                near_limit=int(np.sum(abs(err) > 1.99999)),
                rms=check["final_rms"],
            )
        )
    return rows, [
        dict(x=x, width=u, residual=d, ratio=r) for x, u, d, r in transfer_residuals(e)
    ]


def heat_comparison(case, thermal):
    """Use one feed and baseline convention for all three enthalpy paths."""
    from .thermal_path import T0, integrate, fusion, Q, check
    from .fusion_tests import heating_path

    family, a, b = featured(case)
    z = 0.595
    mass = 74.551 * (1 - z) + 42.394 * z
    rows = []
    for name, vec in zip(("A", "B", "Both +7"), (a, b, None)):
        if vec is None:
            assert thermal["c"] == 7 and thermal["name"] == "both"
            c = thermal["c"]
            grid = np.array(thermal["grid"])
            values = np.array(thermal["values"])
            state = check(values, c, grid)
            assert max(state["earlier"], state["err"]) < 2
            f, h = values[:-2].reshape(2, -1)
        else:
            c = 0
            e = Example(family, vec)
            grid = e.grid
            f, h = e.k
            state = e.check(train)
        xe, te = state["xe"], state["te"]
        assert z > xe

        def heat(y):
            terms = [
                fusion(i, te)[1] + 1000 * gas * (integrate(grid, y, i) @ h)
                for i in (0, 1)
            ]
            return (
                (1 - y) * terms[0] + y * terms[1] + c * y * (1 - y) * (te - T0)
            ) / mass

        def drive(i, t):
            p = integrate(grid, z, i)
            return (
                fusion(i, t)[0]
                + gas * t * (np.log(z if i else 1 - z) + p @ f)
                + 1000 * gas * (p @ h)
                + c * (z - i) ** 2 * t * Q(t)
            )

        tl = brentq(lambda t: drive(1, t), te, 1100)
        assert drive(0, tl) < 0
        cp = (
            (1 - z) * 73.597
            + z * (67.693 - 0.00946 * ((tl + te) / 2 - 600))
            + c * z * (1 - z)
        )
        fraction = (1 - z) / (1 - xe)
        first = fraction * heat(xe)
        full = heat(z)
        total = full + cp * (tl - te) / mass
        if vec is not None:
            other = heating_path(e, z)
            assert (
                abs(first - other["first_Jg"]) < 1e-6
                and abs(total - other["total_Jg"]) < 1e-6
            )
        rows.append(
            dict(
                model=name,
                te=te,
                tl=tl,
                fraction=fraction,
                first=first,
                full=full,
                total=total,
            )
        )
    return rows
