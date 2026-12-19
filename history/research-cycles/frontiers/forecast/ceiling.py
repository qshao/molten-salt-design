"""Invert the necessary absolute conditions and test two fixed parents."""

from absolute import data, drive, bounds, root, lower, brentq, np, pd, OUT, c, R
from local import parent, contact, SIMPLE
from math import log
from multiprocessing import Pool


def maxm(s, a, x, T, L):
    def f(m):
        return drive(s, a, bounds(x, L, m, np.inf)[0], T)[0]

    if f(1) >= 0:
        return 1.0
    if f(0) < 0:
        return -1.0
    return brentq(f, 0.0, 1.0)


def minM(s, a, x, T, L):
    def f(M):
        return drive(s, a, bounds(x, L, 0, M)[1], T)[0]

    if f(1) <= 0:
        return 1.0
    return brentq(f, 1.0, 20.0)


def needL(s, a, x, T):
    def f(L):
        return drive(s, a, bounds(x, L, 0, np.inf)[0], T)[0]

    if f(0) >= 0:
        return 0.0
    if f(1.0e9) < 0:
        return np.inf
    return brentq(f, 0.0, 1.0e9)


def scan(u):
    i, s, a, x, t, w, g = u
    rows = []
    for tol in [10.0, 0.0] + ([w] if np.isfinite(w) and w not in (10.0, 0.0) else []):
        Lmin = needL(s, a, x, t - tol)
        for L in [0.0, 6.0, 12.0, 24.0, 50.0, 100.0, 200.0, 1000.0, 1.0e6]:
            m = maxm(s, a, x, t - tol, L)
            M = minM(s, a, x, t + tol, L)
            rows.append(
                dict(
                    id=i,
                    s=s + "-" + a,
                    T=t,
                    g=g,
                    N=len(x),
                    tol=tol,
                    L=L,
                    minL=Lmin,
                    m=m,
                    M=M,
                    ratio=M / m if m > 0 else np.inf,
                )
            )
    return rows


def baseline():
    rows = []
    for j in SIMPLE:
        r = contact(j)
        for k in ["mol", "sp"]:
            for T in np.unique(np.r_[r.T, np.linspace(r.T + 20, 1300, 5)]):
                p = np.linspace(1.0e-7, 1 - 1.0e-7, 1601)
                b = [parent(r, k, x, T) for x in p]
                h = np.array([q.hess / (R * T) for q in b])
                K = 1 + p * (1 - p) * h
                L = max(abs(np.diff(h) / np.diff(p)))
                M = max(K.max(), 1.0)
                m = min(K.min(), 1.0)
                if m <= 0:
                    rows.append(dict(j=j, k=k, T=T, m=m, M=M, L=L))
                    continue
                gaps = []
                for x, v in zip(p[::8], b[::8]):
                    y = np.array([x, 1 - x])
                    q = np.log(y) + v.mu(x) / (R * T)
                    upper, lo = bounds(y, L * 1.005 + 1.0e-7, m - 0.00001, M + 0.00001)
                    gaps.extend([min(upper - q), min(q - lo)])
                assert min(gaps) > -2.0e-9, (j, k, T, L, m, M, min(gaps))
                rows.append(dict(j=j, k=k, T=T, m=m, M=M, L=L, gap=min(gaps)))
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "absolute_parent.csv", index=False)
    print(d.groupby(["j", "k"]).agg({"L": "max", "M": "max", "m": "min"}))


def run():
    with Pool(4) as p:
        A = pd.DataFrame([x for q in p.map(scan, list(data())) for x in q])
    A.to_csv(
        OUT / "ceiling.csv.gz", index=False, compression=dict(method="gzip", mtime=0)
    )
    out = []
    for (L, t), v in A.query("g=='ledger' & (tol==10 or tol==0)").groupby(["L", "tol"]):
        for key, d in [("all", v), *v.groupby("N"), *v.groupby("s")]:
            a = d.loc[d.m.idxmin()]
            b = d.loc[d.M.idxmax()]
            z = d.loc[d.minL.idxmax()]
            out.append(
                dict(
                    L=L,
                    tol=t,
                    part=key,
                    n=len(d),
                    m=a.m,
                    idm=a.id,
                    M=b.M,
                    idM=b.id,
                    ratio=b.M / a.m if a.m > 0 else np.inf,
                    minL=z.minL,
                    idL=z.id,
                )
            )
    q = pd.DataFrame(out)
    q.to_csv(OUT / "ceiling_scores.csv", index=False)
    print(q.query("part=='all' & tol==10").round(5).to_string(index=False))
    baseline()


if __name__ == "__main__":
    run()
