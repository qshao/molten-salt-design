"""Unknown-solid heat and composition feasibility with specified liquid chemical potentials."""

from lc import c, np, pd, MODELS, OUT, R, phi
from dataclasses import dataclass
from functools import lru_cache
from scipy.optimize import linprog
from multiprocessing import Pool
from collections import defaultdict


@dataclass(frozen=True)
class Point:
    i: str
    s: str
    a: str
    x: tuple
    t: float
    width: float
    source: str


def ledger():
    return [
        Point(str(i), q.s, q.a, tuple(q.x), q.t, q.width, q.source)
        for i in c.IDS
        for q in [c.DATA[i]]
    ]


def panel():
    return [
        Point(str(i), s, a, tuple(x), t, w, src + "_" + table)
        for i, s, a, x, t, w, src, mode, table, orig in c.tables()
    ]


def groups(data):
    g = defaultdict(list)
    for q in data:
        g[(q.s, q.a)].append(q)
    return list(g.values())


def shift(q, dt):
    if dt == "wide":
        return 10.0 + (q.width if np.isfinite(q.width) else 0.0)
    return float(dt)


@lru_cache(500000)
def values(k, q, t):
    m = MODELS[k]
    x = np.array(q.x)
    p = m(q.s, q.a, x, t)
    return p


@lru_cache(100000)
def partial(k, q, t):
    # 5 point derivative in T
    h = 0.05
    ds = [values(k, q, t + i * h) for i in [-2, -1, 1, 2]]
    out = values(k, q, t) - t * (ds[0] - 8 * ds[1] + 8 * ds[2] - ds[3]) / (12 * h)
    st = MODELS[k].state(q.s, q.a, np.array(q.x), t)
    assert abs(out @ q.x - st.enthalpy) < 0.001
    return out


@lru_cache(100000)
def status(k, q, t):
    p = values(k, q, t)
    d = c.ps.states(q.s, q.a, p, t)
    x = np.array(q.x)
    V = c.tangent(x)
    st = MODELS[k].state(q.s, q.a, x, t)
    low = 1 + np.linalg.eigvalsh(V.T @ st.h @ V)[0] / (R * t)
    z = max(d, key=lambda v: d[v][0])
    return dict(excess=d[z][0], phase=z, rel=low, terminal=max(d[u][0] for u in q.s))


def support(k, j, g, dt=10, extra=(), exact=False):
    """One constraint per fully liquid state. Last variable is transfer enthalpy H in kJ/mol."""
    B = j.t - shift(j, dt)
    data = [(i, i.t + shift(i, dt)) for i in g]
    data += list(extra)
    p = values(k, j, B)
    h = partial(k, j, B)
    rows = []
    cs = []
    tags = []
    for i, T in data:
        pi = values(k, i, T)
        # w.(pi - p*T/B - h*(1-T/B)) + (1-T/B)*H <= cap*phi(T,B)
        rows.append(np.r_[(pi - p * T / B - h * (1 - T / B)) * 0.001, 1 - T / B])
        cs.append(phi(T, B) * 0.001)
        tags.append(f"{i.i}@{T:.5f}")
    return np.array(rows), np.array(cs), tags


def solve(A, b, objective=None, lim=None):
    n = A.shape[1] - 1
    if objective is None:
        objective = np.r_[np.zeros(n), -1.0]
    return linprog(
        objective,
        A_ub=A,
        b_ub=b,
        A_eq=np.array([np.r_[np.ones(n), 0.0]]),
        b_eq=[1.0],
        bounds=[(0.0, None)] * n + [(lim, None)],
        method="highs",
        options={
            "primal_feasibility_tolerance": 1.0e-9,
            "dual_feasibility_tolerance": 1.0e-9,
        },
    )


def certify(A, b, tags, res):
    """Return a direct dual upper bound after normalizing the H coefficient."""
    y = np.maximum(0.0, -res.ineqlin.marginals)
    y = y / (y @ A[:, -1])
    w = y @ A[:, :-1]
    bound = y @ b - min(w)
    assert abs(bound - res.x[-1]) < 1.0e-4
    assert max(A @ res.x - b) < 5e-7
    return bound, ";".join(f"{tags[i]}={v:.12g}" for i, v in enumerate(y) if v > 1e-8)


def trial(k, j, g, cap=100, dt=10, extra=()):
    B = j.t - shift(j, dt)
    T = j.t + shift(j, dt)
    a = status(k, j, B)
    b = status(k, j, T)
    A, r, tags = support(k, j, g, dt, extra)
    v = solve(A, r * cap)
    res = dict(
        model=k,
        i=j.i,
        s=j.s + "-" + j.a,
        source=j.source,
        n=len(g),
        cap=cap,
        allow=dt,
        B=B,
        T=T,
        low=a["excess"],
        high=b["excess"],
        pure_high=b["terminal"],
        phase=a["phase"],
        phase_high=b["phase"],
        curvature=min(a["rel"], b["rel"]),
        status=v.status,
        extra=len(extra),
    )
    if v.success:
        bound, proof = certify(A, r * cap, tags, v)
        res.update(H=bound, proof=proof, x="/".join(f"{a:.7f}" for a in v.x[:-1]))
    elif v.status == 3:
        res.update(H=np.inf)
    elif v.status == 2:
        res.update(H=-np.inf)
    else:
        raise RuntimeError(v.message)
    return res


def task(args):
    k, pname, g, dt, cap = args
    return [dict(panel=pname, **trial(k, q, g, cap, dt)) for q in g]


def summarize(v):
    rows = []
    for keys, g in v.groupby(["model", "panel", "allow", "cap"]):
        row = dict(zip(["model", "panel", "allow", "cap"], keys))
        a = g[g.low <= 0]
        row.update(
            n=len(g),
            too_low=len(a),
            too_high=sum(g.high >= 0),
            pure_too_high=sum(g.pure_high >= 0),
            failed=sum(g.H <= 0),
            under5=sum(g.H < 5),
            under10=sum(g.H < 10),
            under15=sum(g.H < 15),
            low_failed=sum(a.H <= 0),
            low_under5=sum(a.H < 5),
            low_under10=sum(a.H < 10),
            low_under15=sum(a.H < 15),
            min_heat=g.H.min(),
            min_curv=g.curvature.min(),
        )
        rows.append(row)
    return pd.DataFrame(rows)


def run():
    tasks = []
    for k in MODELS:
        for pname, data in [("ledger", ledger()), ("table", panel())]:
            for dt in [10, "wide", 5, 1, 15]:
                for cap in [0, 50, 100, 150, 200] if dt == 10 else [100]:
                    for g in groups(data):
                        tasks.append((k, pname, g, dt, cap))
    with Pool(3) as pool:
        results = pool.map(task, tasks)
    v = pd.DataFrame([p for r in results for p in r])
    v.to_csv(OUT / "support.csv", index=False)
    f = summarize(v)
    f.to_csv(OUT / "support_summary.csv", index=False)
    print(f[f.cap == 100].round(3).to_string(index=False))
    top = v[(v.allow == 10) & (v.cap == 100) & (v.panel == "ledger") & (v.H < 10)]
    print(
        top[["model", "s", "i", "H", "low", "high", "proof"]]
        .sort_values("H")
        .round(3)
        .head(16)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
