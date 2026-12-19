"""Test one signed four-draw term as a diagnostic, without continuous tuning."""

from itertools import combinations
from functools import lru_cache
import numpy as np
from scipy.optimize import root
from study37 import LAWS, TAGS, locate, save, upper, BASE, fmt, rms
from arrests36 import DATA
from events36 import solids
from rubidium36 import polar
from ladder35 import R
from volume36 import base, shift, tangent
from enclose36 import V12
from neighbor36 import Neighbor, change
import csv


@lru_cache(None)
def triples(s, a, scope):
    # Sort by unlike distance, independent of how the salt list is ordered.
    order = np.argsort(polar(s, a)[0])
    return [
        (i, j, k)
        for i, j, k in combinations(order, 3)
        if scope == "all" or (s[i] + s[j] + s[k] == "LKC" and a == "F")
    ]


def correction(s, a, x, scope):
    # f = Δg/RT. Differentiate the polynomial before imposing sum(x)=1.
    f = 0.0
    grad = np.zeros(len(x))
    hess = np.zeros((len(x), len(x)))
    for i, j, k in triples(s, a, scope):
        p, u, v = x[i], x[j], x[k]
        f += 6 * p * u * v * (v - u)
        grad[i] += 6 * u * v * (v - u)
        grad[j] += 6 * p * v * (v - 2 * u)
        grad[k] += 6 * p * u * (2 * v - u)
        hess[i, j] += 6 * v * (v - 2 * u)
        hess[i, k] += 6 * u * (2 * v - u)
        hess[j, k] += 12 * p * (v - u)
        hess[j, j] -= 6 * p * v
        hess[k, k] += 6 * p * u
    return grad - 3 * f, f, hess + hess.T


def variant(scope, sign, parent="JV12"):
    def model(s, a, x, t):
        return LAWS[parent](s, a, x, t) + sign * R * t * correction(s, a, x, scope)[0]

    return model


def add():
    LAWS.update(
        local=variant("local", 1),
        reverse=variant("local", -1),
        global_rule=variant("all", 1),
        Vlocal=variant("local", 1, "V12"),
    )


def solve_targets():
    rows = []
    for spec in TAGS:
        a, s, _, st, src = spec
        if not src:
            continue
        tags = st.split()
        x, t, event = locate(src)
        for temp in [t - 10, t, t + 10]:

            def f(m):
                d = solids(s, a, m, temp)
                return [d[k][0] for k in tags]

            m = root(f, np.zeros(3)).x
            assert max(abs(np.array(f(m)))) < 1.0e-4
            d = solids(s, a, m, temp)
            assert max(v[0] for v in d.values()) < 1e-4
            Y = np.array([d[k][1] for k in tags])
            phi = np.linalg.solve(Y.T, x)
            delta = m - LAWS["JV12"](s, a, x, temp)
            test = R * temp * correction(s, a, x, "all")[0]
            rows.append(
                dict(
                    s=s,
                    a=a,
                    src=src,
                    event=event,
                    T=temp,
                    offset=temp - t,
                    levers=fmt(phi),
                    mu_target=fmt(m),
                    delta_mu=fmt(delta),
                    exchange_delta=delta[2] - delta[1],
                    delta_g=x @ delta,
                    trial_mu=fmt(test),
                    exchange_trial=test[2] - test[1],
                )
            )
    save("chemical_targets", rows)


def evaluate():
    points = []
    ids = [
        int(r["id"])
        for r in csv.DictReader((BASE / "results/final_points.csv").open())
        if r["law"] == "35" and r["primary"] == "1"
    ]
    assert len(ids) == 391
    for name, law in LAWS.items():
        for i in ids:
            q = DATA[i]
            t, first = upper(law, q.s, q.a, np.array(q.x))
            groups = ["all", str(len(q.s))]
            if q.s == "LKC" and q.a == "F":
                groups.append("LKC-F")
            if len(q.s) == 3 and (q.s != "LKC" or q.a != "F"):
                groups.append("other_ternaries")
            if len(q.s) == 3 and i < 675:
                groups.append("tabulated")
            if i in (19, 768):
                groups.append("FLiNaK-CsF")
            points.append(
                dict(
                    law=name,
                    id=i,
                    s=q.s,
                    a=q.a,
                    ref=q.source,
                    x=fmt(q.x),
                    T=q.t,
                    pred=t,
                    solid=first,
                    error=t - q.t,
                    groups=" ".join(groups),
                )
            )
    scores = []
    for name in LAWS:
        for g in (
            "all",
            "2",
            "3",
            "4",
            "LKC-F",
            "other_ternaries",
            "tabulated",
            "FLiNaK-CsF",
        ):
            v = [r for r in points if r["law"] == name and g in r["groups"].split()]
            err = np.array([r["error"] for r in v])
            w = v[np.argmax(abs(err))]
            scores.append(
                dict(
                    law=name,
                    group=g,
                    n=len(err),
                    rms=rms(err),
                    peak=max(abs(err)),
                    worst_id=w["id"],
                    passes=sum(abs(err) < 10),
                    large=sum(abs(err) > 40),
                )
            )
    save("ledger", points)
    save("scores", scores)


def stability():
    rows = []
    chem = sorted({(q.s, q.a) for q in DATA if len(q.s) >= 3})
    for s, a in chem:
        n = len(s)
        N = 16 if n == 3 else 10
        xlist = [np.diff([0, *q, N]) / N for q in combinations(range(1, N), n - 1)]
        for j in range(n):
            for tiny in [0.001, 0.01]:
                for x in [np.ones(n) / n, *np.eye(n)]:
                    x = 0.9 * x + 0.1 / n
                    x[j] = 0
                    x = x / x.sum() * (1 - tiny)
                    x[j] = tiny
                    xlist.append(x)
        worst = {}
        for x in xlist:
            D = tangent(x)
            J = change(Neighbor("C1", "joint", "spring", 1), s, a, x)[2]
            H = shift(V12, s, a, x)[2] + J
            local = correction(s, a, x, "local")[2]
            extra = correction(s, a, x, "all")[2]
            for t in [450.0, 600.0, 750.0, 900.0, 1200.0, 1500.0]:
                main = base(s, a, x, t) + H
                for name, h in [
                    ("JV12", 0),
                    ("local", local),
                    ("Vlocal", local - J),
                    ("reverse", -local),
                    ("global_rule", extra),
                ]:
                    low = 1 + np.linalg.eigvalsh(D.T @ (main + h) @ D)[0]
                    if name not in worst or low < worst[name][0]:
                        worst[name] = (low, t, fmt(x))
        for name, (low, temp, coord) in worst.items():
            rows.append(
                dict(
                    law=name,
                    s=s,
                    a=a,
                    n=len(xlist) * 6,
                    min_curvature=low,
                    T=temp,
                    x=coord,
                )
            )
    save("stability", rows)


if __name__ == "__main__":
    add()
    solve_targets()
    evaluate()
    stability()
