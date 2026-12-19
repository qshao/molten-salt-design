"""Propagation of an uncertain invariant temperature, including phase lever and contact speed."""

from project import (
    c,
    R,
    pd,
    np,
    brentq,
    OUT,
    contact,
    parent,
    invert,
    basis,
    choices,
    EUT,
    predict,
    Pool,
    product,
    system,
    label,
)
from edge_contact import sol
from compatible import sets
from functools import lru_cache


@lru_cache(None)
def coeff(k, a):
    if k == "R":
        return c.ps.drives.__globals__["FUSION"][a]
    return sol["costs"].__globals__["raw"].__globals__["standard"](k, a)[:, 0]


def fusion(k, a, t):
    _, h, b, c0, e, f = coeff(k, a)
    hf = h - c0 * t * t - e * t + 2 * f / t
    if k == "C" and a == "Cl" and c.ps.drives.__globals__["trans"](t) > 0:
        hf += -1806 - 0.00858 * t * t + 13.874 * t
    return hf


def dry(r, k, y, t):
    # Positive enthalpy of pure liquids minus crystal at y, J/mol of salt.
    if k == "LC":
        return 22300.0 if r.a == "F" else 22172.0
    if k == "LR":
        return 18811.0 if r.a == "F" else 13445.0
    h = sum(w * fusion(l, r.a, t) for l, w in zip(r.s, y))
    if len(k) == 1:
        return h
    if r.a == "F":
        a, W, _ = sol["HENRY"][k]
        h -= W * y[r.s.index(a)]
    elif k in ("N+R", "R+N"):
        h -= dict(zip(["N+R", "R+N"], [31027.0, 18325.0]))[k] * y[r.s.index(k[-1])]
    else:
        raise ValueError(k)
    return h


@lru_cache(None)
def derivative(r, b, k):
    U = r.T
    AA = invert(r, b, k)
    x = AA["x"]
    z = parent(r, b, x, U)
    g, d, _ = basis(r, k, x)
    D = system(r.s, r.a, r.p, U)
    L = [D[p][1] for p in r.names]
    y = np.stack(L)
    lever = np.linalg.solve(y.T, [x, 1 - x])
    assert min(lever) > 0
    H = np.array([dry(r, w, vec, U) for w, vec in zip(r.names, L)])
    heat = z.enthalpy + lever @ H
    A = heat / (R * U * U * g)
    pu = np.linalg.solve(y, -H / (R * U * U))
    # d(g_parent/RT)/dU = -H_parent/(R U²)
    # y·p(U) = g_solid(y,U)/(RU) in pure-liquid gauge -> +Hfusion/(RU²)
    pu = -pu
    epsilon = 1e-5
    Hx = (
        parent(r, b, x + epsilon, U).enthalpy - parent(r, b, x - epsilon, U).enthalpy
    ) / (2 * epsilon)
    xe = (pu[0] - pu[1] + Hx / (R * U**2) - A * d) * x * (1 - x) / AA["rel"]
    return dict(
        A=AA["variable"],
        x=x,
        H=heat,
        dx=xe,
        dA=A,
        first=lever[0],
        last=lever[1],
        min_G=AA["minimum"],
    )


def stress_job(opt):
    b, k = opt
    inputs = []
    rows = []
    F = list(sets())
    for j in sorted(EUT):
        r = contact(j)
        if not invert(r, b, k)["valid"]:
            continue
        h = 0.002
        rec = derivative(r, b, k)
        a0 = invert(contact(j, -h), b, k)
        a1 = invert(contact(j, h), b, k)
        da = (a1["variable"] - a0["variable"]) / (2 * h)
        dx = (a1["x"] - a0["x"]) / (2 * h)
        assert abs(da - rec["dA"]) < 5e-8 and abs(dx - rec["dx"]) < 1e-8, (
            j,
            b,
            k,
            rec,
            da,
            dx,
        )
        nominal = dict(
            model=b + "_" + k,
            j=j,
            system=r.key,
            input=r.T,
            da_error=da - rec["dA"],
            dx_error=dx - rec["dx"],
        )
        eps = [-10.0, -5.0, -2.0, 0.0, 2.0, 5.0, 10.0]
        if j == 507:
            eps += [-23.0, 8.0, 18.0]
        if j == 1:
            eps += [-8.0, 8.0]
        for d in sorted(eps):
            rd = contact(j, d)
            v = invert(rd, b, k)
            inputs.append(
                dict(
                    **nominal,
                    **rec,
                    du=d,
                    newU=rd.T,
                    newx=v.get("x"),
                    newA=v.get("variable"),
                    valid=v["valid"],
                    low=rd.lo,
                    high=rd.hi,
                )
            )
            if not v["valid"]:
                continue
            for law in "SH":
                key = label((b, k, law))
                for i, u, src, group, feed, temp, w in F:
                    if j != u:
                        continue
                    t, m, G, s = predict(rd, b, k, law, feed)
                    da0 = rec["dA"] if law == "S" else (rec["dA"] * r.T + rec["A"]) / t
                    gain = np.nan
                    if d == 0:
                        z = parent(r, b, feed, t)
                        a, l, _ = basis(r, k, feed)
                        f = a + l * np.array([1 - feed, -feed])
                        mu = (
                            np.log([feed, 1 - feed])
                            + z.mu(feed) / (R * t)
                            + f * rec["A"] * (1 if law == "S" else r.T / t)
                        )
                        Y = system(r.s, r.a, mu, t)[m][1]
                        gain = -R * t * (Y @ f) * da0 / s
                    rows.append(
                        dict(
                            id=i,
                            group=group,
                            source=src,
                            j=j,
                            system=r.key,
                            model=key,
                            du=d,
                            x=feed,
                            t=temp,
                            width=w,
                            pred=t,
                            error=t - temp,
                            phase=m,
                            rel=G,
                            slope=s,
                            dT=gain,
                        )
                    )
    return inputs, rows


def summarize(z):
    rows = []
    for (j, k, d, g), a in z.groupby(["j", "model", "du", "group"]):
        y = abs(a.error)
        w = a.width
        out = np.maximum(0, y - w)

        def v(z):
            return np.nan if not z.notna().any() else z.max()

        rows.append(
            dict(
                j=j,
                system=contact(j).key,
                model=k,
                du=d,
                group=g,
                n=len(a),
                rms=np.mean(y**2) ** 0.5,
                peak=max(y),
                below10=sum(y < 10),
                inside=sum(y <= w),
                widths=w.notna().sum(),
                max_outside=v(out),
                worst=a.id.loc[y.idxmax()],
                min_gain=-v(-a.dT),
                max_gain=v(a.dT),
            )
        )
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "input_stress_scores.csv", index=False)
    f = s[(s.model == "mol_rad_S") & s.j.isin([1, 3, 7, 507])]
    print(f.pivot(index="du", columns=["j", "group"], values="peak").round(2))
    print(
        s[(s.model == "mol_rad_S") & (s.du == 0)][
            ["system", "group", "rms", "peak", "below10", "min_gain", "max_gain"]
        ]
        .round(3)
        .to_string(index=False)
    )
    q = s[(s.du == 0) & (s.group == "ORNL")]
    print(
        q.sort_values("peak")[["model", "below10", "peak", "rms"]]
        .round(3)
        .head(4)
        .to_string(index=False)
    )
    return s


def run():
    with Pool(3) as p:
        z = p.map(stress_job, product(["mol", "cal", "sp"], ["pair", "rad", "four"]))
    a = pd.DataFrame([v for d, _ in z for v in d])
    a.to_csv(OUT / "invariant_changes.csv", index=False)
    print(
        "input check", a.valid.value_counts(), a[["da_error", "dx_error"]].abs().max()
    )
    f = pd.DataFrame([v for _, d in z for v in d])
    print("failed", sum(f.pred.isna()), sum(f.rel <= 0), sum(f.slope >= 0))
    f.to_csv(OUT / "input_stress.csv", index=False)
    summarize(f)


if __name__ == "__main__":
    run()
