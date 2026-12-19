"""Bound-driven support selection and conditional last-melting intervals."""

from local import (
    lru_cache,
    drive,
    assignment,
    solvent,
    root,
    inputs,
    pool,
    listing,
    contact,
    geometry,
    metrics,
    pd,
    np,
    combinations,
    OUT,
    SIMPLE,
    Pool,
    control,
    R,
)


def spans(r, s, u, P, k, tol, L, nominal=False):
    node = []
    for a in P:
        if a.name == "pure":
            left = right = 0.0
        else:
            left = -drive(r, s, a.x, a.t - tol, k)
            right = -drive(r, s, a.x, a.t + tol, k)
            assert left <= right
        node.append((a, (left + right) * 0.5, (right - left) * 0.5))
    pairs = []
    for (a, v, p), (b, w, q) in combinations(sorted(node, key=lambda t: t[0].u), 2):
        if b.u - a.u <= 1e-10:
            continue
        t, e = geometry(u, a.u, b.u)
        y = v + t * (w - v)
        radius = L * e + abs(1 - t) * p + abs(t) * q
        pairs.append((radius, y, a, b, t, e))
    return pairs


def choose(r, s, x, P, k, tol, L):
    u = solvent(x, s)
    pairs = spans(r, s, u, P, k, tol, L)
    if not pairs:
        return None
    d, y, a, b, t, e = min(pairs, key=lambda z: z[0])
    lo = max(v - rad for rad, v, *_ in pairs)
    hi = min(v + rad for rad, v, *_ in pairs)
    eq = lambda z: root(r, s, x, k, z)
    zlo, zhi = eq(y - d), eq(y + d)
    ok = lo <= hi + 1.0e-10
    m, n = (eq(lo), eq(hi)) if ok else (np.nan, np.nan)
    dv = (u - a.u) / (b.u - a.u)
    return dict(
        left=a.name,
        right=b.name,
        weight=t,
        scale=e,
        leverage=abs(1 - t) + abs(t) * (b.name != "pure"),
        Tmin=zlo,
        Tmax=zhi,
        width_K=zhi - zlo,
        estimate=eq(y),
        inside_pair=0 <= t <= 1,
        Tlinear=a.t + dv * (b.t - a.t),
        possible=ok,
        intersection_low=m,
        intersection_high=n,
        intersection_gap=hi - lo,
        overlap=n - m,
        intersection=(m + n) / 2,
    )


def run(j):
    r = contact(j)
    rows = []
    for v in listing(j):
        s = assignment(r, v.x)
        base = dict(
            j=j,
            system=r.key,
            target=v.id,
            source=v.source,
            panel=v.group,
            x=v.x,
            obs=v.t,
            width=v.width,
            arm=r.s[1 - s],
        )
        for key, (T, h) in control(r, v.x).items():
            base[key] = T
        for how in ["same", "gap", "source", "all"]:
            P = list(inputs(j, s, pool(j, v, how)))
            for k in ("ideal", "mol", "sp", "cal"):
                if k == "cal" and j == 4:
                    continue
                for tol in (2.0, 5.0, 10.0):
                    for L in (2.0, 6.0, 12.0, 24.0):
                        z = choose(r, s, v.x, P, k, tol, L)
                        if z is not None:
                            rows.append(
                                dict(**base, how=how, model=k, tol=tol, L=L, **z)
                            )
    return rows


def score(a):
    z = metrics(a, "estimate")
    z.pop("model")
    ok = a.possible
    v = a.width_K < 20
    err = (a.obs - a.Tmin).clip(upper=0) + (a.obs - a.Tmax).clip(lower=0)
    miss = (a.obs - a.intersection_low).clip(upper=0) + (
        a.obs - a.intersection_high
    ).clip(lower=0)
    return dict(
        **z,
        median_K=a.width_K.median(),
        missing=a.width_K.isna().sum(),
        narrow=v.sum(),
        narrow_pass=((abs(a.estimate - a.obs) < 10) & v).sum(),
        midpass=((abs(0.5 * (a.Tmin + a.Tmax) - a.obs) < 10) & v).sum(),
        covered=(err.abs() < 1e-7).sum(),
        worst_excess=err.abs().max(),
        withinput=(err.abs() <= a.tol + 1e-7).sum(),
        feasible=ok.sum(),
        combined=(miss.abs() < 1.0e-7).sum(),
        intersect_narrow=(a.overlap < 20).sum(),
        combined_med=a.overlap.median() if any(ok) else np.nan,
    )


def summarize(A):
    out = []
    for keys, a in A.groupby(["how", "model", "tol", "L"]):
        how, k, tol, L = keys
        subsets = {"all": a}
        if tol == 2 and L == 6:
            subsets.update({sys: d for sys, d in a.groupby("system")})
            subsets.update({"only_" + sys: d for sys, d in a.groupby("source")})
        for part, d in subsets.items():
            out.append(dict(how=how, model=k, tol=tol, L=L, part=part, **score(d)))
    df = pd.DataFrame(out)
    df.to_csv(OUT / "radius_scores.csv", index=False)
    print(
        df.query("L==6 & tol==2 & part=='all'")
        .round(2)[
            [
                "how",
                "model",
                "rms",
                "maxerr",
                "worst",
                "below10",
                "inside",
                "median_K",
                "narrow",
                "narrow_pass",
                "covered",
                "withinput",
                "feasible",
                "combined",
            ]
        ]
        .to_string(index=False)
    )


if __name__ == "__main__":
    with Pool(4) as pool0:
        A = pd.DataFrame(sum(pool0.map(run, SIMPLE), []))
    A.to_csv(
        OUT / "radius.csv.gz", index=False, compression=dict(method="gzip", mtime=0)
    )
    summarize(A)
