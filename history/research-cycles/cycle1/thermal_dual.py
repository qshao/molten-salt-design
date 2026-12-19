"""Two independent polynomial surfaces for entropy and enthalpy.

Bound every possible solid drive at the target. Convexity constraints at
two temperatures are necessary even if we do not check the temperatures
between them. Variables of the LP are nonnegative witness weights only.
"""

from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
from context40 import MODEL, R, drives, OUT, save
from branch import S, HAL, UNIT, PAIRS, composition, mix, design, prep, terms, cost
from dual36 import solve_exact
from verify_branch import T, U, B, A

FEEDS = {15: A, 751: B}
assert A == composition(15) and B == composition(751)


def vec(x):
    return "|".join(map(str, x))


def span(t, a, b):
    return ((b - t) / (b - a), (t - a) / (b - a))


def expand(v, t, a, b):
    return [k * w for k in span(t, a, b) for w in v]


@lru_cache(None)
def data(lo, hi, order, alpha, interior):
    rows = []
    for t in sorted({F(lo), F(hi), U, T}):
        assert lo <= t <= hi
        x = prep(
            float(t),
            [15] if t in (U, T) else [],
            "bridge",
            alpha,
            order if interior or t in (lo, hi) else 0,
            FEEDS,
        )
        rows.extend((kind, code, z, d, v, t) for kind, code, z, d, v in x)
    return rows


def matrix(rows, n, lo, hi):
    d = design(rows, n)
    u = np.array([float((hi - v[-1]) / (hi - lo)) for v in rows])[:, None]
    return np.column_stack([u * d, (1 - u) * d])


def column(n, r, lo, hi):
    return expand(terms(n, r[2], r[3], r[0]), r[5], lo, hi)


def valid(rows, n, lo, hi, target, M):
    rhs = column(n, target, lo, hi)
    c = np.array([r[4] for r in rows])
    scale = np.array([0.01 if r[0] == "curve" else 1 for r in rows])
    X = M * scale[:, None]
    norms = np.max(abs(X), axis=0)
    res = linprog(
        -scale * c / 1000,
        A_eq=(X / norms).T,
        b_eq=np.array(rhs, float) / norms,
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1.0e-9,
        },
    )
    if not res.success or target[4] + 1000 * res.fun >= -1.0e-6:
        return None
    selected = [rows[i] for i in np.flatnonzero(res.x > 1e-10)]
    z = [column(n, r, lo, hi) for r in selected]
    w = solve_exact(z + [[-v for v in rhs]])
    if w is None or w[-1] <= 0:
        return None
    w = [v / w[-1] for v in w[:-1]]
    assert (
        all(sum(v * b for v, b in zip(w, f)) == u for f, u in zip(zip(*z), rhs))
        and min(w) >= 0
    )
    margin = target[4] - sum(float(v) * r[4] for v, r in zip(w, selected))
    if margin >= -1e-5:
        return None
    return margin, [(r, v) for r, v in zip(selected, w) if v] + [(target, F(-1))]


def endpoints():
    for k, y in zip(S, UNIT):
        yield k, y
    for k, (i, j, p, c) in PAIRS.items():
        yield k, UNIT[j]
        yield k, mix(i, j, c)


def prove(n, lo, hi, alpha=0.0, order=14, interior=False):
    assert isinstance(lo, int) and isinstance(hi, int)
    rows = data(lo, hi, order, alpha, interior)
    M = matrix(rows, n, lo, hi)
    t = float(T)
    m = MODEL(S, HAL, np.array(B, float), t)
    D = drives(S, HAL, np.zeros(3), t)
    f = np.array([D[k] for k in S])
    ans = {}
    lines = []
    test = f"n{n}_{lo}_{hi}_{alpha:g}_{order}_{int(interior)}"
    info = dict(
        test=test,
        degree=n,
        low=lo,
        high=hi,
        alpha=alpha,
        order=order,
        interior=int(interior),
    )
    for phase, y in endpoints():
        target = (
            "target",
            "751_" + phase,
            B,
            y,
            np.array(y, float) @ m - cost(t, phase, y, f),
            T,
        )
        z = valid(rows, n, lo, hi, target, M)
        if z is None:
            continue
        bound, support = z
        ans.setdefault(phase, []).append(bound)
        for (kind, label, x, d, val, temp), w in support:
            lines.append(
                dict(
                    **info,
                    phase=phase,
                    endpoint=vec(y),
                    kind=kind,
                    label=label,
                    x=vec(x),
                    d=vec(d),
                    value=val,
                    T=str(temp),
                    weight=str(w),
                    bound=bound,
                )
            )
    out = info.copy()
    for phase in S:
        out[phase] = ans[phase][0] if phase in ans else ""
    for phase, (i, j, p, c) in PAIRS.items():
        out[phase] = ""
        if len(ans.get(phase, [])) != 2:
            continue
        a, b = ans[phase]
        c = float(c)
        slope = ((b - a) / (R * t) + c * np.log(c) + (1 - c) * np.log1p(-c)) / c
        out[phase] = (
            b if slope >= np.log(c / (1 - c)) else a + R * t * np.logaddexp(0.0, slope)
        )
    out["excluded"] = int(all(out[k] != "" and out[k] < -1e-5 for k in [*S, *PAIRS]))
    return out, lines


if __name__ == "__main__":
    out = []
    lines = []
    for lo, hi in [
        (450, 1500),
        (600, 1300),
        (750, 1250),
        (800, 1100),
        (850, 1000),
        (861, 938),
    ]:
        for n in range(3, 7):
            for alpha in (0, 0.1):
                r, c = prove(n, lo, hi, alpha, order=18)
                out.append(r)
                if r["excluded"]:
                    lines.extend(c)
                print(
                    r["test"],
                    r["excluded"],
                    *[round(r[k], 2) if r[k] != "" else "-" for k in [*S, *PAIRS]],
                    flush=True,
                )
        save(OUT / "thermal_limits.csv", out)
        if lines:
            save(OUT / "thermal_support.csv", lines)
