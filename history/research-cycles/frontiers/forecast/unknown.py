"""Enclose a withheld upper equilibrium without a known eutectic or primary phase."""

from moments import Liquid, consistent
from local import (
    R,
    c,
    np,
    pd,
    contact,
    OUT,
    Pool,
    drive,
    root,
    listing,
    pool,
    SIMPLE,
    control,
    metrics,
    brentq,
    lru_cache,
    series,
)
from shape import Ineq, polynomials, integrate, dual
from collections import Counter


def splits(seq, tol):
    order = sorted(seq, key=lambda w: w.x)
    if any(
        abs(a.x - b.x) < 1.0e-14 and abs(a.t - b.t) > 2 * tol + 1.0e-10
        for a in order
        for b in order
    ):
        return

    def increasing(P):
        return all(
            u.t - v.t <= 2 * tol + 1.0e-10 for k, u in enumerate(P) for v in P[k + 1 :]
        )

    for i in range(len(order) + 1):
        if increasing(order[:i][::-1]) and increasing(order[i:]):
            yield [(v, int(h >= i)) for h, v in enumerate(order)]


def rows(r, split, k, tol, dx=0.0, perturb=0.0, U=900.0):
    def make(v, s, sign):
        x = v.x - sign * (2 * s - 1) * dx
        t = v.t + sign * tol
        b = -sign * drive(r, s, x, t, k) + perturb * abs(1 / t - 1 / U) / R
        return Ineq(v.id, "upper" if sign == 1 else "lower", x, s, sign, b)

    return [make(v, s, sg) for v, w in split for s, sg in ((0, 1), (1, 1), (w, -1))]


def floor(seq, tol):
    return max(400.0, min([v.t for v in seq] + [500]) - tol)


def make(r, x, k, L, con):
    o = Liquid([x, *[w.x for w in con]], L)
    o.apply(con)
    return o


def upper(con, x, L, source, q):
    """Upper on partial specified by source = [(s, signed coefficient), ...]."""
    rhs = np.array([w.b for w in con])
    test = list(con) + [Ineq("t", "target", x, s, 1.0, 0.0) for s, a in source]
    z, p, P = polynomials(test)
    q = np.maximum(q, 0.0)
    # Exact constant-curvature moment is unbounded, cancel it first.
    rhsq = np.r_[q, [-a for s, a in source]]
    gap = rhsq @ z
    if gap != 0.0:
        i = np.argmax(-np.sign(gap) * z[: len(q)])
        assert z[i] * gap < 0.0
        q[i] -= gap / z[i]
        rhsq[i] = q[i]
    assert abs(rhsq @ z) < 1.0e-12 * max(1.0, q.sum())
    K = np.einsum("i,ijk->jk", rhsq, P)
    return q @ rhs + L * sum(integrate(t) * h for t, h in zip(K.T, np.diff(p)))


def zero(r, x, k, w, a):
    def fun(t):
        return sum(u * drive(r, s, x, t, k) for s, u in enumerate(w)) + a

    if fun(400.0) <= 0.0:
        return 400.0
    if fun(1550.0) >= 0.0:
        return 1550.0
    return brentq(fun, 400.0, 1550.0, xtol=1e-9)


def envelope(r, x, k, L, con):
    o = make(r, x, k, L, con)
    p = [o.value(x, s) for s in (0, 1)]
    low = []
    high = []
    primal = []
    maxres = 0.0
    for s in range(2):
        for sg in (1, -1):
            z = o.solve(-sg * p[s], tol=1.0e-9)
            if not z.solved:
                z = o.solve(-sg * p[s], tol=1.0e-7)
            if not z.solved:
                return dict(status=z.status)
            maxres = max(maxres, o.check(z.x))
            d = upper(con, x, L, [(s, sg)], o.multipliers[1:])
            w = np.eye(2)[s]
            a = zero(r, x, k, w, d * sg)
            if sg == 1:
                high.append(a)
            else:
                low.append(a)
            primal.append(z.obj + d)
    # Optimize simultaneous pure-phase pressures at the current T. The weight
    # on each phase is its dual multiplier. Every such weight proves a bound.
    u = max(low)
    H = max(high)
    best = u
    wp = float(np.argmax(low))
    for it in range(6):
        o2 = make(r, x, k, L, con)
        a = o2.var()
        W = [o2.value(x, s) for s in (0, 1)]
        for s in (0, 1):
            o2.ge(a - W[s] - drive(r, s, x, u, k))
        z = o2.solve(a, tol=1.0e-9)
        if not z.solved:
            return dict(status="mixture_" + z.status)
        maxres = max(maxres, o2.check(z.x))
        wt = np.maximum(0.0, o2.multipliers[-2:])
        wt /= sum(wt)
        d = -upper(con, x, L, [(s, -v) for s, v in enumerate(wt)], o2.multipliers[1:-2])
        lo = zero(r, x, k, wt, d)
        bound = max(zero(r, x, k, np.eye(2)[s], W[s].val(z.x)) for s in (0, 1))
        if lo > best:
            best = lo
            wp = wt[1]
        if bound - best < 1.0e-5:
            break
        u = lo
    return dict(
        status="ok",
        low=best,
        high=H,
        lower_pure=max(low),
        gain=best - max(low),
        weight=wp,
        w_high=int(np.argmax(high)),
        high0=high[0],
        high1=high[1],
        steps=it + 1,
        res=maxres,
        Tgap=bound - best,
        Agap=max(abs(np.asarray(primal))),
    )


def thresholds(con):
    o, z = consistent(con, tol=1.0e-9)
    if not z.solved:
        return np.inf, np.nan, z.status
    q = np.maximum(0.0, o.multipliers[1:])
    lo = dual(con, q)[0] if max(q) > 1e-6 and z.obj > 1e-7 else 0.0
    return z.obj, lo, z.status


def test(job):
    j, v, how, k, tol, Ls = job
    r = contact(j)
    seq = pool(j, v, how)
    base = dict(
        j=j,
        system=r.key,
        target=v.id,
        source=v.source,
        panel=v.group,
        how=how,
        model=k,
        x=v.x,
        tol=tol,
        obs=v.t,
        width=v.width,
        inputs=len(seq),
    )
    for name, (T, h) in control(r, v.x).items():
        base[name] = T
    trials = []
    summary = []
    S = list(splits(seq, tol))
    for split in S:
        if not len(split):
            continue
        edge = sum(s == 0 for a, s in split)
        con = rows(r, split, k, tol)
        val, lo, status = thresholds(con)
        for L in Ls:
            if lo > L + 1.0e-7:
                t = dict(status="excluded")
            else:
                t = envelope(r, v.x, k, L, con)
            trials.append(
                dict(**base, L=L, branch=edge, lower=lo, primal=val, solver=status, **t)
            )
    for L in Ls:
        allT = [t for t in trials if t["L"] == L]
        ok = [t for t in allT if t["status"] == "ok"]
        unresolved = sum(t["status"] not in ("ok", "excluded") for t in allT)
        st = dict(
            **base, L=L, options=len(S), compatible=len(ok), unresolved=unresolved
        )
        if not seq:
            st["status"] = "missing"
        elif unresolved:
            st["status"] = "unresolved"
        elif not ok:
            st["status"] = "conflict"
        else:
            a = min(t["low"] for t in ok)
            b = max(t["high"] for t in ok)
            st.update(
                status="bounded",
                low=a,
                high=b,
                span=b - a,
                estimate=(a + b) / 2,
                gap=max(t["Tgap"] for t in ok),
                gain=a - min(t["lower_pure"] for t in ok),
            )
        summary.append(st)
    return trials, summary


def jobs():
    for j in SIMPLE:
        for v in listing(j):
            for k in ("mol", "sp", "cal"):
                if j == 4 and k == "cal":
                    continue
                for how in ["same", "gap", "source"]:
                    for tol in (2.0, 5.0, 10.0):
                        yield j, v, how, k, tol, (6.0, 12.0, 24.0)


def score(d):
    A = d[d.status == "bounded"]
    err = abs(A.estimate - A.obs)
    W = A.span < 20
    return dict(
        n=len(d),
        bounded=len(A),
        missing=sum(d.status == "missing"),
        unclear=sum(d.status == "unresolved"),
        median=A.span.median() if len(A) else np.nan,
        narrow=sum(W),
        pass_narrow=sum(W & (err < 10)),
        covered=sum(err <= 0.5 * A.span),
        overlap=sum(err <= 0.5 * A.span + A.tol),
        below10=sum(err < 10),
        rms=np.sqrt(np.mean(err**2)),
        maxerr=err.max(),
        gain=A.gain.max(),
        large=sum(A.gain > 0.01),
    )


def run():
    trials = []
    summary = []
    with Pool(4) as P:
        for n, (a, b) in enumerate(P.imap(test, jobs(), chunksize=4)):
            trials.extend(a)
            summary.extend(b)
            if n % 400 == 0:
                print(n, Counter(z["status"] for z in trials), flush=True)
    df = pd.DataFrame(summary)
    A = pd.DataFrame(trials)
    A.to_csv(
        OUT / "splits.csv.gz", index=False, compression=dict(method="gzip", mtime=0)
    )
    df.to_csv(
        OUT / "unknown.csv.gz", index=False, compression=dict(method="gzip", mtime=0)
    )
    agg = []
    for (h, k, t, L), v in df.groupby(["how", "model", "tol", "L"]):
        for part, b in [
            ("all", v),
            ("Basin", v[v.source == "Basin"]),
            *v.groupby("system"),
        ]:
            agg.append(dict(how=h, model=k, tol=t, L=L, part=part, **score(b)))
    B = pd.DataFrame(agg)
    B.to_csv(OUT / "unknown_scores.csv", index=False)
    print(A.status.value_counts())
    print(B.query("part=='all' & model=='mol'").round(3).to_string(index=False))


if __name__ == "__main__":
    run()
