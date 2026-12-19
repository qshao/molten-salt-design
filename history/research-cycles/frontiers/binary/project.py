"""One invariant temperature supplies a mixing amplitude and independently predicts x."""

from edge_contact import c, np, pd, R, OUT, EUT, contact, h, drive, system, brentq
from count_law import orig, State, from_raw
from caloric import heat
from functools import lru_cache
from dataclasses import dataclass
from itertools import product
from link_test import feeds, basin, stats
from multiprocessing import Pool
from scipy.optimize import root_scalar


@lru_cache(100000)
def parent(r, key, x, t):
    if key == "mol":
        return orig(r, x, t)
    if key == "cal":
        return heat(r.s, r.a, x)
    assert key == "sp"
    a, b = c.decompose.__globals__["empirical"](r.s, r.a)
    h, d0, k0 = c.decompose.__globals__["poly"](a, x)
    s, d1, k1 = c.decompose.__globals__["poly"](b, x)
    p = h - t * s
    d = d0 - t * d1
    k = k0 - t * k1
    z = x * (1 - x)
    w = 1 - 2 * x
    return State(z * p, w * p + z * d, -2 * p + 2 * w * d + z * k, z * h, 0.0)


@lru_cache(None)
def stiffness(r):
    a, b = c.decompose.__globals__["interaction"](r.s, r.a, r.T)[1]
    return (a - b) / ((a + b) / 2)


def basis(r, key, x):
    q = x * (1 - x)
    w = 1 - 2 * x
    if key == "pair":
        return q, w, -2.0
    if key == "four":
        return q * q, 2 * w * q, 2 * w * w - 4 * q
    assert key == "rad"
    d = stiffness(r)
    v = 1 + d * (x - 0.5)
    return q / v, (w - q * d / v) / v, (-2 - 2 * w * d / v + 2 * q * (d / v) ** 2) / v


@lru_cache(None)
def invert(r, base, b):
    if base == "cal" and r.i in (4, 5):
        return dict(valid=False, status="no_calorimetry")
    a, d = r.p

    def eq(x):
        p = parent(r, base, x, r.T)
        u, v, k = basis(r, b, x)
        gap = x * a + (1 - x) * d - h(x) - p.g / (R * r.T)
        A = gap / u
        slope = a - d - np.log(x / (1 - x)) - p.grad / (R * r.T) - v * A
        rel = 1 + x * (1 - x) * (p.hess / (R * r.T) + A * k)
        return slope, A, rel

    # Check derivative sign topology so a liquid-liquid split is visible.
    grid = np.r_[1e-7, np.linspace(0.002, 0.998, 151), 1 - 1e-7]
    v = [eq(x)[0] for x in grid]
    roots = [
        brentq(lambda x: eq(x)[0], a0, b0, xtol=1.0e-14)
        for a0, b0, u0, v0 in zip(grid, grid[1:], v, v[1:])
        if u0 > 0 and v0 <= 0
    ]
    if not roots:
        return dict(valid=False, status="no_turn")
    root = max(roots, key=lambda x: eq(x)[1])
    e, A, rel = eq(root)
    G = [
        1
        + x
        * (1 - x)
        * (parent(r, base, x, r.T).hess / (R * r.T) + A * basis(r, b, x)[2])
        for x in grid
    ]
    valid = bool(r.valid and r.lo < root < r.hi and min(G) > 0 and len(roots) == 1)
    return dict(
        x=root,
        given=r.x,
        delta=root - r.x,
        variable=A,
        rel=rel,
        minimum=min(G),
        n=len(roots),
        valid=valid,
        status="ok" if valid else "guard",
    )


def state(r, base, b, law, x, t):
    p = parent(r, base, x, t)
    A = R * invert(r, base, b)["variable"]
    q, d, k = basis(r, b, x)
    scale = A * (t if law == "S" else r.T)
    return State(
        p.g + q * scale,
        p.grad + d * scale,
        p.hess + k * scale,
        p.enthalpy + (scale * q if law == "H" else 0.0),
        p.cp,
    )


def predict(r, base, b, law, x):
    def v(t):
        z = state(r, base, b, law, x, t)
        p = z.mu(x) / (R * t) + np.log([x, 1 - x])
        return drive(r.s, r.a, p, t)

    def u(t):
        return v(t)[0]

    if u(400) <= 0 or u(1550) >= 0:
        return np.nan, "none", np.nan, np.nan
    t = brentq(u, 400.0, 1550.0)
    z = state(r, base, b, law, x, t)
    s = (u(t + 0.002) - u(t - 0.002)) / 0.004
    return t, v(t)[1], 1 + x * (1 - x) * z.hess / (R * t), s


def label(opt):
    return "_".join(opt)


def choices():
    return list(product(["mol", "sp", "cal"], ["pair", "rad", "four"], "SH"))


def task(opt):
    base, b, law = opt
    rows = []
    inversion = []
    for j in sorted(EUT):
        r = contact(j)
        z = invert(r, base, b)
        inversion.append(dict(contact=j, system=r.key, model=label(opt), **z))
        if z["valid"]:
            x = z["x"]
            a = state(r, base, b, law, x, r.T)
            p = a.mu(x) / (R * r.T) + np.log([x, 1 - x])
            assert max(abs(p - r.p)) < 1.0e-8
            assert abs(drive(r.s, r.a, p, r.T)[0]) < 0.0001
    for ds, F in [("eut", feeds()), ("basin", basin())]:
        for i, j, x, T, d in F:
            r = contact(j)
            z = invert(r, base, b)
            aux = dict(
                group=ds,
                model=label(opt),
                system=r.key,
                id=i,
                contact=j,
                x=x,
                t=T,
                width=d,
                input_ok=z["valid"],
                status=z["status"],
            )
            if not z["valid"]:
                rows.append(aux)
                continue
            t, phase, G, s = predict(r, *opt, x)
            rows.append(dict(**aux, pred=t, phase=phase, error=t - T, G=G, slope=s))
    return rows, inversion


def summary(f):
    base = c.errors(OUT.parent / "transfer" / "bridge")
    scores = []
    sub = []
    extra = []
    g = f[f.group == "eut"]
    sets = {"all": set(g.id), "cal": set(g[~g.contact.isin([4, 5])].id)}
    sets["common"] = set.intersection(
        *(set(v[v.pred.notna()].id) for _, v in g.groupby("model"))
    )
    for name in ["study38", "SP"] + list(g.model.unique()):
        s = g[g.model == name]
        d = (
            dict(zip(s[s.pred.notna()].id, s[s.pred.notna()].error))
            if name not in ("study38", "SP")
            else base[name]
        )
        ref = base["study38"]
        for lab, ids in sets.items():
            vals = {i: d.get(i, ref[i]) for i in sorted(ids)}
            scores.append(
                dict(native=len(ids.intersection(d)), **stats(vals, name, ref, lab))
            )
        for j in sorted(EUT):
            ids = set(g[g.contact == j].id)
            vals = {i: d.get(i, ref[i]) for i in sorted(ids)}
            sub.append(
                dict(
                    native=len(ids.intersection(d)),
                    **stats(vals, name, ref, contact(j).key),
                )
            )
    for k, g in f[f.group == "basin"].groupby("model"):
        err = g.error.abs()
        extra.append(
            dict(
                model=k,
                rms=np.mean(err**2) ** 0.5,
                peak=err.max(),
                n=sum(err.notna()),
                below10=sum(err < 10),
                inside=sum(err <= 2),
            )
        )
    pd.DataFrame(sub).to_csv(OUT / "projection_edges.csv", index=False)
    pd.DataFrame(extra).to_csv(OUT / "projection_basin.csv", index=False)
    z = pd.DataFrame(scores)
    z.to_csv(OUT / "projection_scores.csv", index=False)
    print(
        z[z.panel == "all"]
        .sort_values("peak_K")[
            [
                "model",
                "n",
                "native",
                "rms_K",
                "equal_system_rms_K",
                "peak_K",
                "peak_id",
                "above40",
                "below10",
                "all_pass",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


def run():
    with Pool(3) as pool:
        z = pool.map(task, choices())
    inv = pd.DataFrame([r for _, v in z for r in v])
    inv.to_csv(OUT / "projection_input.csv", index=False)
    print(inv.groupby(["status", "model"]).size().to_string()[:550])
    f = pd.DataFrame([r for v, _ in z for r in v])
    f.to_csv(OUT / "projection.csv", index=False)
    print("unstable feeds", sum(f.G <= 0), sum(f.slope >= 0))
    summary(f)


if __name__ == "__main__":
    run()
