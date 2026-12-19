"""Source swaps and common-ground consequences for the NaF-KF-CsF diagram.

Alternative contact experiments live only inside a transaction. No benchmark
rows are changed on disk. The virtual indices 770-772 are local to this file.
"""

from dataclasses import replace
from contextlib import contextmanager
import csv
import numpy as np
import pandas as pd
from base import N, X, OUT, DATA, base, groups, trial, vertices, solid_u, states
from total import Case, construct, scores
from interval import (
    I,
    IR,
    inv,
    mix,
    diff,
    log,
    exp,
    times,
    plus,
    minus,
    dot,
    feed,
    temp,
    down,
    up,
    proof,
    drives,
    dec,
)
from independent import heat
from pair_support import support


@contextmanager
def alternative(key, correction=0.0):
    path = (
        OUT.parents[2]
        / "mathematical-thermodynamics"
        / "overlap36"
        / "inputs"
        / "ternary.csv"
    )
    old = DATA[15]
    assert len(DATA) == 770
    ref = {
        r.source: replace(old, source=r.source, x=(r.a, r.b, r.c), t=r.T, target=r.T)
        for r in pd.read_csv(path).itertuples()
        if r.source in ("D8_56", "D8_57", "D8_58")
    }
    assert old.x == ref["D8_56"].x and old.t == ref["D8_56"].t and old.source == "D8_56"
    try:
        DATA.extend(ref["D8_" + str(k)] for k in range(56, 59))
        r = ref["D8_" + str(key)]
        DATA[15] = replace(r, t=r.t + correction, target=r.t + correction)
        X.cache_clear()
        base.cache_clear()
        yield
    finally:
        DATA[15] = old
        del DATA[770:]
        X.cache_clear()
        base.cache_clear()


def D(x, y):
    return dot(x, [log(a / b) for a, b in zip(x, y)])


def upper(i, j, w):
    # Donsker-Varadhan twice with r=(w+u*s)/(1+u) exactly,
    # so that (1+u)*r-u*s=w despite rounding the dual directions.
    wn = np.array([float(z.mid) for z in w])
    _, z = support(X(i), X(j), wn)
    r = X(i) * np.exp(z)
    s = X(j) * np.exp(-z)
    u = dec((wn - r) @ (r - s) / ((r - s) @ (r - s)))
    assert u >= 0
    s = list(map(dec, s))
    s = times(1 / sum(s), s)
    r = times(1 / (1 + u), plus(w, times(u, s)))
    return (1 + u) * D(r, feed(i)) + u * D(s, feed(j))


def check(i, j, T, L, m=I(".3"), M=I("1.6")):
    # If no crystal survives at i,T then the drive at j,L must be at most
    # the right side below. Any substituted solid is a convex combination
    # of its endpoint costs since mixing entropy cancels.
    U = temp(751) - 10
    x, y = feed(i), feed(j)
    b = plus(minus(mix(N, x, U), mix(N, x, T)), minus(mix(N, y, L), mix(N, y, U)))
    b = plus(b, minus(diff(N, L), diff(N, T)))
    ell = [log(v / u) for u, v in zip(x, y)]
    rows = []
    for k, v, H in vertices(N):
        w = list(map(dec, v))
        assert 1 in sum(w)
        gain = upper(i, j, w)
        loss = dec(H) * (1 / L - 1 / T) / IR - dot(w, b)
        bound = m * dot(w, ell) + (M - m) * gain - loss
        rows.append(
            dict(
                i=i,
                j=j,
                Ti=float(T.mid),
                Tj=float(L.mid),
                key=k,
                m=float(m.mid),
                M=float(M.mid),
                S_upper=up(gain),
                loss_lower=down(loss),
                drive_upper=up(bound),
            )
        )
    return rows


def predictions():
    rows = []
    with alternative(57):
        for i, j, t, keys in [
            (749, 750, None, "C KC"),
            (752, 750, None, "K NK"),
            (770, 751, "914.04", "N K C KC NK"),
            (772, 751, "854.88", "N K C KC NK"),
            (772, 750, "885.84", "N"),
        ]:
            z = check(i, j, I(t) if t else temp(i) + 10, temp(j) - 10)
            for a in z:
                a["used"] = a["key"] in keys.split()
                if a["used"]:
                    assert a["drive_upper"] < 0, a
            rows.extend(z)
        # These conditions apply to any sample with these histories and
        # curvature, even without using the alternate coexistence condition.
        for i in (749, 750, 751, 752, 770, 771, 772):
            for a in range(830, 1050, 10):
                h = heat(N, feed(i), I(a), I(a + 10))
                assert min(h.values()) > 0, (i, a, h)
    df = pd.DataFrame(rows)
    print(df[df.used].round(6).to_string(index=False))
    df.to_csv(OUT / "source_bounds.csv", index=False)


def generate():
    trials = []
    edges = []
    for key, fix in [("ref57", 0.0), ("ref57_C", 0.15)]:
        with alternative(57, fix):
            o = Case(
                groups["sodium"],
                floor=0.3,
                bound=1.6,
                radius=9.5,
                low_choices={750: ("N", 0)},
                bins=20,
                spare=1e-6,
            )
            pr, edge = construct(o)
            edge["group"] = key
            edges.append(edge)
            roots = pr.roots()
            for i, q in pr.Q.items():
                T, phase = roots[i]
                if i == 15:
                    phase = "N+NK+KC"
                trials.append(
                    dict(
                        group=key,
                        i=i,
                        source=DATA[i].source,
                        q0=q[0],
                        q1=q[1],
                        q2=q[2],
                        T=T,
                        error=T - DATA[i].t,
                        phase=phase,
                    )
                )
    pd.DataFrame(trials).to_csv(OUT / "source_trials.csv", index=False)
    pd.concat(edges).to_csv(OUT / "source_edge.csv", index=False)


def verify():
    checks = []
    summary = []
    rows = list(csv.DictReader((OUT / "source_trials.csv").open()))
    edges = list(csv.DictReader((OUT / "source_edge.csv").open()))
    for key, fix in [("ref57", 0.0), ("ref57_C", 0.15)]:
        with alternative(57, fix):
            src = [dict(r, i=int(r["i"])) for r in rows if r["group"] == key]
            assert [r["i"] for r in src] == groups["sodium"]
            edge = [r for r in edges if r["group"] == key]
            assert len({(r["i"], r["omit"], r["side"]) for r in edge}) == 6 * len(src)
            checks.append(
                proof(key, src, edge, I(".3"), I("1.6"), temp(751) - 10, I("9.5"))
            )
            for r in src:
                i = r["i"]
                x = feed(i)
                q = [I(r["q" + str(k)]) for k in range(3)]
                if i == 15:
                    q = minus(inv(N, temp(i)), mix(N, x, temp(i)))
                for a in range(830, 1050, 10):
                    lo = I(a)
                    hi = I(a + 10)
                    h = heat(N, x, lo, hi)
                    if min(h.values()) <= 0:
                        D0 = drives(N, plus(mix(N, x, lo), q), lo)
                        for k, v in h.items():
                            assert v > 0 or D0[k] - v * (1 / lo - 1 / hi) / IR < 0
                if i != 15:
                    for side in (-1, 1):
                        t = I(r["T"]) + side * I(".000001")
                        dr = drives(N, plus(mix(N, x, t), q), t)
                        assert (
                            max(map(up, dr.values())) < 0
                            if side == 1
                            else dr[r["phase"]] > 0
                            and all(v < 0 for k, v in dr.items() if k != r["phase"])
                        )
            for part, ids in [
                ("all", groups["sodium"]),
                ("upper", groups["sodium"][1:]),
                ("ref57", [15, *range(752, 757), *range(764, 768)]),
                ("ref56", [*range(749, 752), *range(757, 764)]),
            ]:
                summary.append(
                    dict(
                        group=key,
                        set=part,
                        **scores([float(r["error"]) for r in src if r["i"] in ids]),
                    )
                )
    pd.concat(checks).to_csv(OUT / "source_checks.csv", index=False)
    df = pd.DataFrame(summary)
    print(df.round(5).to_string(index=False))
    df.to_csv(OUT / "source_fit.csv", index=False)


if __name__ == "__main__":
    import sys

    predictions()
    if "--verify" not in sys.argv:
        generate()
    verify()
