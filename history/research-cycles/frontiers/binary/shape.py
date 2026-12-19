"""Simultaneous necessary smoothness of a binary liquid at a reference temperature."""

from compatible import sets, c, R, np, pd, OUT, contact, EUT, Pool, product, lru_cache
from band import transfer, limits
from scipy.optimize import linprog
from math import fsum, sqrt
from collections import namedtuple

Row = namedtuple("Row", "id source group x t width")
Ineq = namedtuple("Ineq", "id sense x s sign b")
SIMPLE = (1, 4, 7, 10, 507)


@lru_cache(None)
def data():
    return list(sets())


@lru_cache(None)
def records(j, part):
    seq = [Row(i, src, grp, x, t, w) for i, k, src, grp, x, t, w in data() if k == j]
    if part == "all":
        return seq
    if part == "withBasin33":
        return [v for v in seq if v.source in ("Basin", "SP_ref33")]
    if part == "withBasin88":
        return [v for v in seq if v.source in ("Basin", "SP_ref88")]
    if part == "withOpen":
        return [v for v in seq if v.source in ("SP_ref24", "ORNL_open")]
    if part == "withFilled":
        return [v for v in seq if v.source in ("SP_ref24", "ORNL_filled")]
    return [v for v in seq if part in (v.source, v.group)]


def panels(j):
    return {
        1: ["all"],
        4: ["all", "Lipkina", "Deadmore", "SP_ref49"],
        7: [
            "all",
            "ledger",
            "Basin",
            "SP_ref33",
            "SP_ref88",
            "withBasin33",
            "withBasin88",
        ],
        10: ["all"],
        507: [
            "all",
            "ledger",
            "ORNL",
            "ORNL_open",
            "ORNL_filled",
            "withOpen",
            "withFilled",
        ],
    }[j]


def qs(r, points, kind="reference", tol=10.0, anchor=False, dx=0.0, check=True):
    """All returned inequalities have form sign times excess partial ≤ b."""
    assert r.i in SIMPLE and all(len(k) == 1 for k in r.names)

    def allowance(v):
        return tol if tol is not None else v.width

    def row(v, s, positive):
        sign = -1 if positive else 1
        x = v.x - sign * (2 * s - 1) * dx
        t = v.t + sign * allowance(v)
        m, d = transfer(r, x, t, kind)
        if kind == "free":
            m = np.zeros(2)
        base = c.ps.drives(r.s, r.a, R * t * (np.log([x, 1 - x]) + m), t)
        assert set(base) == set(r.s)
        return Ineq(
            v.id,
            "lower" if positive else "upper",
            x,
            s,
            sign,
            d - sign * base[r.s[1 - s]] / (R * t),
        )

    constraints = []
    ambiguous = []
    if anchor:
        for s in (0, 1):
            for sign in (-1, 1):
                constraints.append(
                    Ineq("anchor", "fixed", r.x, s, sign, sign * r.gamma[1 - s])
                )
    if not points:
        raise ValueError("empty")
    for v in points:
        possibilities = []
        for s in (0, 1):
            constraints.append(row(v, s, False))
            if not check:
                continue
            # Reaching this solid at x when a colder feed is already liquid
            # farther along its own branch is impossible if its drive drops on heating.
            other = [
                w
                for w in points
                if (w.x - v.x) * (2 * s - 1) >= 2 * dx - 1e-14
                and v.t - allowance(v) > w.t + allowance(w) + 1e-10
            ]
            if (
                anchor
                and (r.x - v.x) * (2 * s - 1) >= dx - 1.0e-14
                and v.t - allowance(v) > r.T + 1e-10
            ):
                other.append("anchor")
            if not other:
                possibilities.append(s)
        if check:
            if len(possibilities) == 0:
                return constraints, "order:" + v.id
            if len(possibilities) == 1:
                constraints.append(row(v, possibilities[0], True))
            else:
                ambiguous.append(v.id)
    return constraints, " ".join(ambiguous)


def polynomials(rows, n=1):
    u = np.unique([0.0, 1.0, *[w.x for w in rows]])
    pts = np.unique(np.r_[u, np.linspace(0, 1, n + 1)])
    mid = (pts[1:] + pts[:-1]) / 2
    width = np.diff(pts)
    N = len(rows)
    # Polynomial on each interval is a + b y + c y² with y=(z-mid)/halfwidth.
    const = np.zeros(N)
    Q = np.zeros((N, 3, len(mid)))
    for i, w in enumerate(rows):
        x = w.x
        const[i] = -0.5 * w.sign * ((1 - x) if w.s else x) ** 2
        if w.s:
            left = mid < x
            Q[i, 0, left] = const[i]
            Q[i, 0, ~left] = -0.5 * w.sign * (1 - mid[~left]) ** 2
            Q[i, 1, ~left] = 0.5 * w.sign * (1 - mid[~left]) * width[~left]
            Q[i, 2, ~left] = -0.125 * w.sign * width[~left] ** 2
        else:
            left = mid < x
            Q[i, 0, left] = -0.5 * w.sign * (x - mid[left]) * (x + mid[left])
            Q[i, 1, left] = 0.5 * w.sign * mid[left] * width[left]
            Q[i, 2, left] = 0.125 * w.sign * width[left] ** 2
    return const, pts, Q


def integrate(abc):
    a, b, c0 = abc
    knots = [-1.0, 1.0]
    if c0 == 0.0:
        if b != 0.0:
            knots.append(-a / b)
    else:
        D = b * b - 4 * a * c0
        if D > 0:
            h = -0.5 * (b + np.copysign(sqrt(D), b))
            if h:
                knots.extend([h / c0, a / h])
    z = sorted(t for t in knots if -1.0 <= t <= 1.0)
    return 0.5 * fsum(
        abs((u - t) * (a + b * (t + u) / 2 + c0 * (t * t + t * u + u * u) / 3))
        for t, u in zip(z, z[1:])
    )


def dual(rows, q, n=1):
    z, p, Q = polynomials(rows, n)
    q = np.maximum(q, 0.0)
    gap = q @ z
    if not np.any(q):
        return 0.0, 0.0, 0.0, q
    if gap:
        j = np.argmax(-np.copysign(1.0, gap) * z)
        assert gap * z[j] < 0
        q[j] -= gap / z[j]
    b = np.array([v.b for v in rows])
    total = fsum(q * b)
    joint = np.einsum("i,ijl->jl", q, Q)
    obj = fsum(integrate(y) * w for y, w in zip(joint.T, np.diff(p)))
    assert abs(q @ z) < 2e-10 * max(1, sum(q))
    return (
        max(0.0, -total / obj) if obj > 1e-13 else (np.inf if total < -1.0e-9 else 0.0),
        -total,
        obj,
        q,
    )


def solve(rows, n=50, detail=False):
    z, p, Q = polynomials(rows, n)
    N = len(p) - 1
    F = (Q[:, 0] + Q[:, 2] / 3) * np.diff(p)
    A = np.column_stack([z, F, np.zeros(len(z))])
    I = np.eye(N)
    V = np.column_stack([np.zeros(2 * N), np.vstack([I, -I]), -np.ones(2 * N)])
    B = np.vstack([A, V])
    rhs = np.r_[[v.b for v in rows], np.zeros(2 * N)]
    order = np.r_[np.zeros(N + 1), 1.0]
    opt = dict(primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9)
    r = linprog(
        order, A_ub=B, b_ub=rhs, bounds=(None, None), method="highs", options=opt
    )
    if not r.success:
        return dict(status="LP_" + str(r.status)), None
    q = -r.ineqlin.marginals[: len(z)]
    lo, area, norm, q = dual(rows, q)
    hi = r.fun
    residual = max(B @ r.x - rhs)
    used = " ".join(f"{v.id}/{v.s}/{v.sense[0]}" for v, a in zip(rows, q) if a > 1e-7)
    ans = dict(
        status="ok",
        low=lo,
        high=hi,
        gap=hi - lo,
        area=area,
        norm=norm,
        residual=residual,
        active=sum(q > 1e-7),
        ids=used,
    )
    assert lo <= hi + 1.0e-5 * max(1, hi), (lo, hi)
    return ans, (p, r.x, q) if detail else None


def one(job):
    j, subset, kind, tol, anchor, dx, U, xi = job
    r = contact(j, U - c.DATA[j].t, xi - c.DATA[j].x[0])
    L, M, S = limits(r)
    pts = records(j, subset)
    rows, flag = qs(r, pts, kind, tol, anchor, dx)
    details = []
    result = dict(
        j=j,
        system=r.key,
        part=subset,
        n=len(pts),
        thermal=kind,
        width=tol,
        anchor=anchor,
        dx=dx,
        U=r.T,
        xi=r.x,
        study38=M,
        SP=S,
        contact=L,
        ambiguous=flag,
    )
    if flag.startswith("order"):
        return dict(**result, status="order"), details
    ans, z = solve(rows, 42, True)
    if ans["status"] == "ok" and ans["gap"] > 0.02 * max(1, ans["low"]):
        new, v = solve(rows, 135, True)
        if v is not None and new["low"] >= ans["low"] - 1e-6:
            ans, z = new, v
    if z is not None:
        p, w, q = z
        details = [
            dict(**row._asdict(), weight=a) for row, a in zip(rows, q) if a > 0.0
        ]
    return dict(**result, **ans), details


def jobs():
    for j in SIMPLE:
        r = contact(j)
        for part in panels(j):
            for thermal in ["reference", "heat", "free"]:
                if thermal == "heat" and j == 4:
                    continue
                for tol in [10.0] + ([None] if part == "Basin" else []):
                    for anchor, dx in product([False, True], [0.0, 0.001, 0.005, 0.01]):
                        yield (j, part, thermal, tol, anchor, dx, r.T, r.x)
    for u, x in [(948.15, 0.27), (917.15, 0.33)]:
        for part, thermal, dx in product(
            panels(507), ["reference", "heat", "free"], [0.0, 0.005]
        ):
            yield (507, part, thermal, 10.0, True, dx, u, x)


def run():
    with Pool(3) as p:
        v = p.map(one, list(jobs()))
    z = pd.DataFrame([dict(job=i, **a) for i, (a, d) in enumerate(v)])
    z.to_csv(OUT / "smoothness.csv", index=False)
    pd.DataFrame([dict(job=i, **r) for i, (a, d) in enumerate(v) for r in d]).to_csv(
        OUT / "smoothness_dual.csv", index=False
    )
    print(z.groupby("status").size())
    g = z[(z.dx == 0) & (z.thermal == "reference") & ((z.j != 507) | (z.U == 940.15))]
    print(
        g.pivot_table(
            index=["j", "part", "width"],
            columns=["anchor"],
            values="low",
            dropna=True,
            observed=True,
        ).round(2)
    )
    print(
        g[g.width.isna()][
            ["job", "part", "width", "anchor", "dx", "low", "high", "ids"]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
