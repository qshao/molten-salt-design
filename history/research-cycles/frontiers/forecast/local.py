"""Binary final melting from nearby measurements with a fixed terminal crystal."""

from pathlib import Path
import sys
from functools import lru_cache
from dataclasses import dataclass
from math import log
from itertools import combinations

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "binary"))
from shape import SIMPLE, records
from project import c, R, np, pd, parent, contact, brentq, system
from band import limits
from sensitivity import fusion
from multiprocessing import Pool

OUT = HERE.parent / "results" / "forecast"
OUT.mkdir(exist_ok=True)


def series(v):
    if v.source in ("Deadmore", "SP_ref49"):
        return "Deadmore"
    if v.source.startswith("ORNL_"):
        return "ORNL"
    return v.source


@dataclass(frozen=True)
class Input:
    name: str
    x: float
    t: float
    u: float
    src: str
    width: float


def assignment(r, x):
    # At equality assign the B-rich arm (test the alternative separately).
    return int(x > r.x + 1e-10)


def solvent(x, s):
    return x if s == 1 else 1 - x


def listing(j):
    return records(j, "all")


@lru_cache(400000)
def pure(r, s, t):
    return c.ps.drives(r.s, r.a, np.zeros(2), t)[r.s[1 - s]] / (R * t)


@lru_cache(None)
def tm(r, s):
    return brentq(lambda t: pure(r, s, t), 400, 1550.0)


@lru_cache(500000)
def drive(r, s, x, t, k):
    value = pure(r, s, t) + log(solvent(x, s))
    if k == "ideal" or x in (0.0, 1.0):
        return value
    return value + parent(r, k, x, t).mu(x)[1 - s] / (R * t)


def root(r, s, x, k, d):
    f = lambda t: drive(r, s, x, t, k) + d
    if f(400.0) <= 0.0 or f(1550.0) >= 0.0:
        return np.nan
    return brentq(f, 400.0, 1550.0, xtol=1e-9)


@lru_cache(None)
def control(r, x):
    return {
        name: c.tr.upper(m, r.s, r.a, np.array([x, 1 - x]))
        for name, m in c.ps.controls().items()
    }


def inputs(j, s, allowed):
    r = contact(j)
    yield Input("pure", float(s), tm(r, s), 1.0, "pure", 0.0)
    for v in allowed:
        if assignment(r, v.x) == s:
            yield Input(v.id, v.x, v.t, solvent(v.x, s), series(v), v.width)


def pool(j, v, how, grid=None):
    seq = listing(j)
    if how in ("same", "gap"):
        seq = [w for w in seq if series(v) == series(w) and w.source == v.source]
    elif how == "source":
        seq = [w for w in seq if series(v) != series(w)]
    elif how == "all":
        seq = [w for w in seq if abs(w.x - v.x) > 0.005 + 1e-10]
    else:
        raise ValueError(how)
    if how == "source":
        return seq
    if grid is not None:
        return [w for w in seq if w.id in grid and w.id != v.id]
    if how == "gap":
        return [w for w in seq if abs(w.x - v.x) > 0.10 + 1e-10]
    return [w for w in seq if abs(w.x - v.x) > 1e-10]


def pair(u, P):
    """Bracketing endpoints or the nearest two. Ties use the earlier record."""
    seq = list({round(v.u, 12): v for v in reversed(P)}.values())
    lo = sorted([v for v in seq if v.u <= u], key=lambda v: -v.u)
    hi = sorted([v for v in seq if v.u > u], key=lambda v: v.u)
    if min(len(lo), len(hi)) > 0:
        return lo[0], hi[0]
    if len(hi) > 1:
        return hi[0], hi[1]
    return None


def geometry(u, a, b):
    # Interpolate in q=(1-u)^2/2. Unit-Lipschitz residual curvature gives a
    # signed third moment exactly for a linearly changing curvature.
    v, y, z = [1 - i for i in (u, a, b)]
    t = (v - y) * (v + y) / ((z - y) * (z + y))
    error = abs((v - y) * (v - z) * (v + (y * z) / (y + z))) / 3
    assert abs(error - abs(v**3 - (1 - t) * y**3 - t * z**3) / 3) < 1e-10
    return t, error


def details(j, v, how):
    r = contact(j)
    s = assignment(r, v.x)
    u = solvent(v.x, s)
    P = list(inputs(j, s, pool(j, v, how)))
    meta = dict(
        j=j,
        system=r.key,
        target=v.id,
        source=v.source,
        block=series(v),
        panel=v.group,
        how=how,
        phase=r.s[1 - s],
        x=v.x,
        u=u,
        obs=v.t,
        width=v.width,
        n=len(P),
    )
    for name, (T, h) in control(r, v.x).items():
        meta[name] = T
        meta[name + "_phase"] = h
    p = pair(u, P)
    if p is None:
        return dict(**meta, kind="missing")
    a, b = p
    dx = (u - a.u) / (b.u - a.u)
    t, e = geometry(u, a.u, b.u)
    kind = "inside" if dx >= 0.0 else "beyond"
    z = dict(
        **meta,
        kind=kind,
        a=a.name,
        b=b.name,
        ua=a.u,
        ub=b.u,
        Ta=a.t,
        Tb=b.t,
        ordered=a.t < b.t,
        eta=t,
        Lscale=e,
        leverage=abs(1 - t) + abs(t) * (b.name != "pure"),
        linear=a.t + dx * (b.t - a.t),
        logarithm=1 / (1 / a.t + log(u / a.u) / log(b.u / a.u) * (1 / b.t - 1 / a.t)),
    )
    for k in ["ideal", "mol", "sp", "cal"]:
        if k == "cal" and j == 4:
            continue
        A = -drive(r, s, a.x, a.t, k)
        B = 0.0 if b.name == "pure" else -drive(r, s, b.x, b.t, k)
        d = A + t * (B - A)
        T = root(r, s, v.x, k, d)
        z[k] = T
        z[k + "_d"] = d
        z[k + "_slope"] = (B - A) / (0.5 * ((1 - a.u) ** 2 - (1 - b.u) ** 2))
        if not np.isfinite(T):
            continue
        z[k + "_heat"] = (
            R
            * T
            * T
            * (drive(r, s, v.x, T - 0.002, k) - drive(r, s, v.x, T + 0.002, k))
            / 0.004
        )
        if k != "ideal":
            g = parent(r, k, v.x, T).hess / (R * T)
        else:
            g = 0.0
        z[k + "_factor"] = 1 + (g + z[k + "_slope"]) * u * (1 - u)
    return z


def metrics(df, k):
    ok = df[k].notna()
    partial = df[ok]
    err = partial[k] - partial.obs
    w = partial.width.dropna()
    er = err.loc[w.index].abs()
    return dict(
        model=k,
        n=len(df),
        predicted=len(err),
        rms=np.sqrt(np.mean(err**2)),
        balanced=np.sqrt((err**2).groupby(partial.system).mean().mean()),
        maxerr=err.abs().max(),
        below10=(err.abs() < 10.0).sum(),
        above40=(err.abs() > 40.0).sum(),
        passing=(err.abs().groupby(partial.system).max() < 10.0).sum(),
        worst=partial.target.loc[err.abs().idxmax()] if len(err) else "-",
        widths=len(er),
        inside=(er <= w).sum(),
        outside=(er - w).clip(lower=0).max(),
        nonpositive_heat=(partial[k + "_heat"] <= 0).sum()
        if k + "_heat" in partial
        else None,
        unstable=(partial[k + "_factor"] <= 0).sum()
        if k + "_factor" in partial
        else None,
    )


def jobs(j):
    return [
        details(j, v, how)
        for how in ("same", "gap", "source", "all")
        for v in listing(j)
    ]


def run():
    with Pool(4) as p:
        rows = sum(p.map(jobs, SIMPLE), [])
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "local.csv", index=False)
    blocks = []
    for how, g in df.groupby("how"):
        A = g[g.kind != "missing"]
        tests = dict(
            all=A,
            bracket=A[A.kind == "inside"],
            extrap=A[A.kind == "beyond"],
            ledger=A[A.panel == "ledger"],
            strong=A[A.leverage <= 2],
            paired=A[A.j != 4],
        )
        for s, b in A.groupby("system"):
            tests[s] = b
        for s, b in A.groupby("source"):
            tests["src_" + s] = b
        for part, u in tests.items():
            if not len(u):
                continue
            for k in [
                "study38",
                "SP",
                "linear",
                "logarithm",
                "ideal",
                "mol",
                "sp",
                "cal",
            ]:
                if k == "cal" and 4 in u.j.to_list():
                    continue
                blocks.append(dict(how=how, part=part, **metrics(u, k)))
    B = pd.DataFrame(blocks)
    B.to_csv(OUT / "local_scores.csv", index=False)
    print(df.groupby(["how", "kind"]).size())
    print(B[B.part == "all"].round(2).to_string(index=False))


if __name__ == "__main__":
    run()
