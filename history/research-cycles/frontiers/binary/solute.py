"""Two-state response of an arbitrary ideal mixture of neutral associates in a binary."""

from shape import records, SIMPLE, panels, OUT, np, pd, product, c, R, lru_cache
from terminal import point, drive
from sensitivity import fusion
from scipy.optimize import linprog
from scipy.special import expit, logsumexp
from scipy.optimize import brentq
from itertools import combinations_with_replacement
from dataclasses import dataclass


@dataclass(frozen=True)
class Test:
    z: float
    w: float
    d: float
    delta: float


def limit(n, z, w, d, delta):
    """Minimize the sign-test numerator over the support of two pure weights."""
    k = np.arange(1, n + 1)
    D = d + delta
    p = -np.expm1(-d * k)
    q = -np.expm1(-D * k)
    a = z * (n * p + k * np.exp(-d * k))
    b = w * (n * q + k * np.exp(-D * k))
    M = np.outer(a, q) - np.outer(p, b)
    v = np.diag(M)
    i, j = np.triu_indices(n)
    A = v[i] + v[j] - M[i, j] - M[j, i]
    B = M[i, j] + M[j, i] - 2 * v[j]
    t = np.clip(np.divide(-B, 2 * A, out=np.zeros(len(A)), where=A > 1.0e-15), 0, 1)
    t = np.where((A <= 1.0e-15) & (v[i] < v[j]), 1.0, t)
    val = v[j] + t * (B + A * t)
    ix = val.argmin()
    return dict(
        minimum=val[ix],
        uniform=v[-1],
        pure_i=i[ix] + 1,
        pure_j=j[ix] + 1,
        mix=t[ix],
        monomer=v[0],
        excluded=val[ix] > 1e-12,
    )


@lru_cache(None)
def counts(n, uniform):
    return np.array(
        [
            (m, k)
            for m in range(1, n + 1)
            if not uniform or m == n
            for k in range(m + 1)
        ],
        float,
    ).T


def inequalities(n, test, lo, hi, uniform=False):
    z, w, d, delta = test.z, test.w, test.d, test.delta
    m, k = counts(n, uniform)
    a = np.exp(k * lo - m * delta)
    b = np.exp(k * hi - m * delta)
    p = np.where(k == 0, np.exp(m * d), 0.0)
    # componentwise necessary inequalities, all evaluated against P
    A = np.array(
        [
            p - 1,
            1 - p,
            z * m - k,
            a - 1,
            1 - b,
            (k - w * m) * np.where(k >= w * m, a, b),
        ]
    )
    return A


def trial(n, test, lo, hi, uniform=False):
    A = inequalities(n, test, lo, hi, uniform)
    scale = np.max(abs(A), axis=1)
    a = A / scale[:, None]
    # Seek a nonnegative weighted sum strictly positive for every count.
    r = linprog(
        [0.0] * 6 + [-1],
        A_ub=np.column_stack([-a.T, np.ones(a.shape[1])]),
        b_ub=np.zeros(a.shape[1]),
        A_eq=[np.r_[np.ones(6), 0]],
        b_eq=[1.0],
        bounds=[(0, None)] * 6 + [(None, None)],
        method="highs",
        options=dict(
            primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9
        ),
    )
    if not r.success:
        raise ArithmeticError(r.message)
    y = np.maximum(0, r.x[:6]) / scale
    return np.min(y @ A), y


def cover(n, test, uniform=False, depth=14):
    low, high = test.delta / test.w, test.delta / test.z
    stack = [""]
    cert = []
    while stack:
        path = stack.pop()
        i = int("0" + path, 2)
        d = 2 ** len(path)
        lo = low + (high - low) * i / d
        hi = low + (high - low) * (i + 1) / d
        gap, y = trial(n, test, lo, hi, uniform)
        if gap > 1.0e-10:
            cert.append(
                dict(
                    path="r" + path,
                    gap=gap,
                    **{"y" + str(i): v for i, v in enumerate(y)},
                )
            )
            continue
        g, _ = trial(n, test, (lo + hi) / 2, (lo + hi) / 2, uniform)
        if g <= 1.0e-10 or len(path) >= depth:
            return [], (lo + hi) / 2
        stack += [path + "0", path + "1"]
    return cert, None


def create(v, h):
    return Test(
        1 - v["y"], 1 - v["x"], drive(1.0, v["B"]), h * (1 / v["A"] - 1 / v["B"]) / R
    )


def scan():
    ans = []
    cert = []
    for (i, j), (p, a), dx, dt, h in product(
        [(64, 65), (52, 54)],
        [(0, 0), (2, 2)],
        [0.0, 0.005],
        [0, 2, 5],
        [15000, 20000, 25000, 30000, 32000],
    ):
        v = point(i, j, p, a, dx, dt, h)
        test = create(v, h)
        for uniform in [False, True]:
            for n in range(1, 13):
                r = limit(n, **test.__dict__)
                ok = r["uniform"] > 1e-12 if uniform else r["excluded"]
                q = []
                u = None
                detail = i == 64 and (p == 2 or dx == 0.0) and dt == 0
                if detail:
                    if n == 1:
                        sub = test.d < -np.log1p(
                            -test.z
                        ) or test.d + test.delta > -np.log1p(-test.w)
                        assert ok <= sub
                    q, u = cover(n, test, uniform)
                    for line in q:
                        cert.append(dict(job=len(ans), **line))
                ans.append(
                    dict(
                        job=len(ans),
                        hot=i,
                        cold=j,
                        px=p,
                        dx=dx,
                        dt=dt,
                        H=h,
                        n=n,
                        equal=uniform,
                        **test.__dict__,
                        **r,
                        closed=ok,
                        tested=detail,
                        proof=len(q),
                        trial=u,
                    )
                )
    z = pd.DataFrame(ans)
    z.to_csv(OUT / "solute.csv", index=False)
    pd.DataFrame(cert).to_csv(OUT / "solute_proof.csv", index=False)
    f = z[z.tested]
    print(
        f.groupby(["px", "dx", "H", "equal"])
        .agg(
            closed=("closed", "sum"),
            proof=("proof", lambda a: sum(a > 0)),
            bins=("proof", "sum"),
        )
        .to_string()
    )
    return z


if __name__ == "__main__":
    scan()
