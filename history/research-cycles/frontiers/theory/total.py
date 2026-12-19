"""Cross-contact tests on the full mixing function at an anchor temperature."""

from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import expit, xlogy
from base import (
    OUT,
    DATA,
    MODELS,
    R,
    N,
    L,
    X,
    groups,
    base,
    d,
    coexist,
    anchor,
    root,
    scores,
)
from problem import Case, Problem
from pair_support import support


def limit(floor, lo=851.2, u=None):
    if u is None:
        u = DATA[751].t - 10
    x, y = X(15), X(751)
    S, delta = support(x, y, np.eye(3)[0])
    q = coexist(N, lo) - base(15, lo)
    l = np.log(y / x)
    deficit = -base(15, u)[0] - q[0] - d(N, u)[0]
    M = floor + (deficit - floor * l[0]) / S
    return M, delta


def fixed_751(o, eps=0):
    assert o.s == N
    m, t = o.floor, o.t0
    y, x = X(751), X(15)
    low = coexist(N, o.anchor_T) - base(15, o.anchor_T)
    _, delta = limit(m, o.anchor_T, t)
    ll = np.log(y / x)
    return (
        low
        + base(15, t)
        - base(751, t)
        + m * ll
        + (o.bound - m) * ((1 - eps) * delta + eps * 0.5 * ll)
    )


@lru_cache(None)
def binary(pair, t, u):
    a = np.array([u, 1 - u])
    return MODELS["study38"](pair, "F", a, t) / (R * t)


def scalar_edge(o, i, q, omit, side):
    assert o.model == "study38"
    pair = o.s.replace(o.s[omit], "")
    m = o.floor
    M = o.bound
    v = np.delete(q + base(i, o.t0), omit)
    lx = np.delete(np.log(X(i)), omit)

    def partial(u):
        x = np.array([u, 1 - u])
        w = binary(pair, o.t0, u) - v
        h = np.log(x) - lx
        if side == 1:
            return w - m * h
        return M * h - w

    def der(u):
        z = partial(u)
        return z[0] - z[1]

    lo, hi = 1e-14, 1 - 1e-14
    if der(lo) >= 0:
        u = lo
    elif der(hi) <= 0:
        u = hi
    else:
        u = brentq(der, lo, hi, xtol=2e-15)
    p = partial(u)
    # Both entries are lower supports at this point.
    return u, p.min(), np.array([u, 1 - u]) @ p


def boundaries(o, Q):
    rows = []
    for i, q in Q.items():
        for omit in range(3):
            for side in [1, -1]:
                u, lower, val = scalar_edge(o, i, q, omit, side)
                rows.append(
                    dict(i=i, omit=omit, side=side, u=u, lower=lower, value=val)
                )
    return pd.DataFrame(rows)


def case(key):
    if key == "spread":
        return Case(
            groups["sodium"],
            floor=0.3172,
            bound=6.197,
            bins=18,
            spare=1e-7,
            low_choices={750: ("NK", 0.025)},
        )
    if key == "sharp":
        return Case(
            groups["sodium"],
            floor=0.12,
            bound=6.05213,
            bins=24,
            low_choices={750: ("NK", 0.025)},
            spare=5e-8,
        )
    if key == "limiting":
        return Case(
            groups["sodium"],
            floor=0.12,
            bound=limit(0.12)[0],
            bins=24,
            low_choices={750: ("NK", 0.025)},
        )
    if key == "broad":
        return Case(
            groups["sodium"],
            floor=0.12,
            bound=6.1,
            bins=24,
            radius=9.5,
            low_choices={750: ("NK", 0.025)},
            spare=1e-5,
        )
    if key == "li":
        return Case(
            groups["lithium"],
            t0=850.0,
            floor=0.4,
            bound=2.3,
            bins=24,
            radius=9.5,
            spare=1e-5,
        )
    if key == "li950":
        return Case(
            groups["lithium"],
            t0=950.0,
            floor=0.4,
            bound=2.13,
            bins=24,
            radius=9.5,
            spare=1e-5,
        )
    raise KeyError(key)


def construct(o, fix=None, debug=False, objective=None):
    pr = Problem(o)
    if fix is not None:
        target = fixed_751(o, fix)
        for a, b in zip(pr.q[751], target):
            pr.sys.equal(a - b)
    for iteration in range(25):
        r = pr.solve(0 if objective is None else objective(pr), tol=1e-9)
        if debug:
            print(r.status, r.primal_residual, flush=True)
        if r.primal_residual > 1e-7 or not np.isfinite(r.obj):
            raise ArithmeticError("conic solve", r.status, r.primal_residual)
        if pr.e in o.ids:
            pr.Q[pr.e] = coexist(o.s, o.anchor_T) - base(pr.e, o.anchor_T)
        if fix is not None:
            pr.Q[751] = target
        pr.zsol = {
            i: q + base(i, o.t0) - o.floor * np.log(X(i)) for i, q in pr.Q.items()
        }
        edge = boundaries(o, pr.Q)
        violations = edge[edge.lower <= 1e-9]
        if violations.empty:
            break
        for v in violations.itertuples():
            pr.edge(v.i, v.omit, v.u)
    else:
        raise ArithmeticError("violated binary supports")
    return pr, edge


def run():
    rows = []
    stat = []
    edges = []
    for key in ["sharp", "limiting", "broad", "li", "li950", "spread"]:
        o = case(key)
        pr, edge = construct(o, {"sharp": 7e-7, "limiting": 0}.get(key), True)
        edge["group"] = key
        edges.append(edge)
        roots = pr.roots()
        errors = []
        for i, q in pr.Q.items():
            T, phase = roots[i]
            if i == pr.e:
                phase = "N+NK+KC" if o.s == N else "L+K+LC"
            e = T - DATA[i].t
            errors.append(e)
            rows.append(
                dict(
                    group=key, i=i, q0=q[0], q1=q[1], q2=q[2], T=T, error=e, phase=phase
                )
            )
        cross = pr.crossslack()
        res = pr.residual()
        critical = key == "limiting"
        check = min(
            v for (i, j), v in cross.items() if not (critical and {i, j} == {15, 751})
        )
        dmin = -max(
            v
            for (i, k), v in res.items()
            if k != "anchor" and not (critical and i == 751 and k == "low")
        )
        assert check > 1e-12 and dmin > 1e-9 and edge.lower.min() > 1e-9
        if critical:
            assert abs(errors[o.ids.index(751)] + 10) < 1e-7
        else:
            assert max(abs(np.array(errors))) < o.radius
        z = scores(errors)
        if critical:
            z["strict"] = 19
        stat.append(
            dict(
                group=key,
                t0=o.t0,
                m=o.floor,
                M=o.bound,
                **z,
                edge_slack=edge.lower.min(),
                contact_slack=check,
                phase_slack=dmin,
                status=pr.r.status,
            )
        )
    for name, df in [
        ("total", pd.DataFrame(rows)),
        ("total_edge", pd.concat(edges)),
        ("total_fit", pd.DataFrame(stat)),
    ]:
        df.to_csv(OUT / (name + ".csv"), index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    run()
