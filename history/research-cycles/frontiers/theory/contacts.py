"""Feasible contacts, continuous boundary separation and independent endpoint checks."""

from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import logsumexp, xlogy, expit
from scipy.optimize import brentq
from base import OUT, X, N, L, groups, DATA, Bp, base, coexist, anchor, root, scores
from problem import Case, Problem


def edge_max(vec, ix, c, lam, a):
    # Max over (u,1-u) of vec·x - c h(x) - lam/2 (a·x)^2.
    # In logit coordinates the zero is bounded whenever c>0.
    i, j = ix
    k = lam * (a[i] - a[j])
    assert c > 0 and c + min(lam, 0) * (a[i] - a[j]) ** 2 / 4 >= -1e-10
    b = (vec[i] - vec[j] - k * a[j]) / c
    h = k * (a[i] - a[j]) / c
    z = brentq(
        lambda z: z - b + h * expit(z), min(b, b - h) - 1, max(b, b - h) + 1, xtol=1e-13
    )
    u = expit(z)
    y = np.zeros_like(vec)
    y[i] = u
    y[j] = 1 - u
    return y @ vec - c * xlogy(y, y).sum() - lam / 2 * (a @ y) ** 2, u


def violations(case, Q):
    w = case.bound
    assert case.mode == "correction" and w is not None
    c = case.c
    lam = case.lam
    a = np.array(case.vec)
    assert w > c + lam * np.ptp(a) ** 2 / 4
    rows = []
    for i, q in Q.items():
        x = X(i)
        v = q + Bp(x, c, lam, a)
        for omit in range(3):
            ix = [l for l in range(3) if l != omit]
            for side, vec, c0, lm in [
                (1, v, c, lam),
                (-1, w * np.log(x) - v, w - c, -lam),
            ]:
                val, u = edge_max(vec, ix, c0, lm, a)
                rows.append(dict(i=i, omit=omit, side=side, u=u, residual=val))
    return pd.DataFrame(rows)


def configuration(group, **options):
    s = DATA[groups[group][0]].s
    o = Case(
        groups[group],
        mode="correction",
        radius=9.5,
        c=0.66 if s == N else 0.38,
        bound=9 if s == N else 1.8,
        bins=24,
        spare=2e-5,
        pair_spare=1e-6,
        edge_spare=1e-5,
    )
    return o.change(**options)


def construct(o, loss="norm", debug=False):
    pr = Problem(o)
    if loss == "norm":
        for q in pr.q.values():
            for var in q:
                pr.sys.square(var, 1)
    elif loss == "weighted":
        for i, q in pr.q.items():
            for idx, var in enumerate(q):
                pr.sys.square(var, X(i)[idx])
    elif loss == "slack":
        pass
    else:
        raise ValueError(loss)
    for it in range(40):
        r = pr.solve(0, tol=1e-9)
        edge = violations(o, pr.Q)
        fail = edge[edge.residual > -0.8 * o.edge_spare]
        if debug:
            print(r.status, r.primal_residual, len(fail), edge.residual.max())
        if not r.solved and r.primal_residual > 1e-8:
            raise ArithmeticError((r.status, r.primal_residual))
        if fail.empty:
            break
        for z in fail.itertuples():
            pr.edge(z.i, z.omit, z.u)
    else:
        raise ArithmeticError("edge separation stalled")
    assert min(pr.crossslack().values()) > 0.75 * o.pair_spare
    assert max(pr.residual().values()) < 1e-8
    # Set the exact invariant plane and recheck all margins.
    if pr.e in pr.ids and o.anchor_T:
        pr.Q[pr.e] = coexist(pr.s, o.anchor_T) - base(pr.e, o.anchor_T)
        pr.zsol[pr.e] = pr.Q[pr.e] + Bp(X(pr.e), o.c, o.lam, pr.a)
    assert min(pr.crossslack().values()) > 0.7 * o.pair_spare
    assert max(pr.residual().values()) < 1e-8
    assert violations(o, pr.Q).residual.max() < -0.7 * o.edge_spare
    return pr


def run():
    summaries = []
    contacts = []
    viol = []
    cross = []
    for group in ["sodium", "original", "other", "lithium", "8a", "8b"]:
        o = configuration(group)
        pr = construct(o, debug=True)
        vals = []
        for i, q in pr.Q.items():
            t, phase = root(pr.s, X(i), q)
            if i == pr.e:
                phase = "N+NK+KC" if pr.s == N else "L+K+LC"
            err = t - DATA[i].t
            vals.append(err)
            contacts.append(
                dict(
                    group=group,
                    i=i,
                    q0=q[0],
                    q1=q[1],
                    q2=q[2],
                    T=t,
                    phase=phase,
                    error=err,
                )
            )
        assert max(abs(np.array(vals))) < 9.5
        edge = violations(o, pr.Q)
        edge["group"] = group
        viol.append(edge)
        for (i, j), slack in pr.crossslack().items():
            cross.append(dict(group=group, i=i, j=j, slack=slack))
        summaries.append(
            dict(
                group=group,
                **scores(vals),
                c=o.c,
                lam=o.lam,
                bound=o.bound,
                phase_slack=-max(
                    v for k, v in pr.residual().items() if k[1] != "anchor"
                ),
                cross_slack=min(pr.crossslack().values()),
                edge_slack=-edge.residual.max(),
                status=pr.r.status,
            )
        )
    for key, df in [
        ("witness", pd.DataFrame(contacts)),
        ("edge", pd.concat(viol)),
        ("cross", pd.DataFrame(cross)),
        ("fit", pd.DataFrame(summaries)),
    ]:
        df.to_csv(OUT / (key + ".csv"), index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    run()
