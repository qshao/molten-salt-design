"""Necessary simultaneous intervals at arbitrary amplitude, stable liquid over assay range."""

from project import (
    contact,
    c,
    OUT,
    R,
    np,
    pd,
    invert,
    basis,
    parent,
    brentq,
    system,
    choices,
    label,
    EUT,
    feeds,
    basin,
    Pool,
    product,
)
from nr_check import extract
from functools import lru_cache
from edge_screen import input_for


def sets():
    meta = c.groups("source")
    for i, j, x, t, w in feeds():
        yield str(i), j, meta[i], "ledger", x, t, w
    for i, j, x, t, w in basin():
        yield "B" + str(i), j, "Basin", "Basin", x, t, w
    for v in extract().itertuples(index=False):
        if v.role == "upper":
            yield (
                "O" + str(v.id),
                507,
                "ORNL_" + v.style,
                "ORNL",
                v.x,
                v.observed,
                np.nan,
            )


@lru_cache(120000)
def parts(r, b, k, x, t):
    z = parent(r, b, x, t)
    p = z.mu(x) / (R * t) + np.log([x, 1 - x])
    a, d, _ = basis(r, k, x)
    q = a + np.array([1 - x, -x]) * d
    assert min(q) > 0
    return p, q


def cut(r, b, k, x, t, dx, high, detail=False):
    """High assay bound for lower T gives a lower bound on A. Low for upper T gives upper."""
    p, q = parts(r, b, k, x + dx, t)
    if dx:
        p0, q0 = parts(r, b, k, x - dx, t)
        which = [high, not high]
        p = np.where(which, p, p0)
        q = np.where(which, q, q0)

    def top(a):
        return max((f, h) for h, (f, y) in system(r.s, r.a, p + a * q, t).items())

    a = brentq(lambda z: top(z)[0], -1e5, 1e5, xtol=1.0e-12)
    d, h = top(a)
    assert abs(d) < 1.0e-5
    if detail:
        y = system(r.s, r.a, p + a * q, t)[h][1]
        return a, h, y[0], p, q
    return a, h


def chance(bk):
    b, k = bk
    out = []
    for i, j, s, panel, x, t, w in sets():
        r = contact(j)
        inv = invert(r, b, k)
        if not inv["valid"]:
            continue
        for dx in [0.0, 0.001, 0.005, 0.01]:
            for tol, mode in [(10.0, "ten")] + (
                [(w, "reported")] if np.isfinite(w) else []
            ):
                lo, hlo = cut(r, b, k, x, t - tol, dx, True)
                hi, hhi = cut(r, b, k, x, t + tol, dx, False)
                for law in "SH":
                    a = lo if law == "S" else lo * (t - tol) / r.T
                    d = hi if law == "S" else hi * (t + tol) / r.T
                    nom = inv["variable"]
                    out.append(
                        dict(
                            id=i,
                            source=s,
                            panel=panel,
                            system=r.key,
                            j=j,
                            x=x,
                            t=t,
                            mode=mode,
                            tol=tol,
                            dx=dx,
                            model=label((b, k, law)),
                            A=nom,
                            lower=a,
                            upper=d,
                            low_phase=hlo,
                            high_phase=hhi,
                            pass_nominal=(
                                a < nom < d if mode == "ten" else a <= nom <= d
                            ),
                        )
                    )
    return out


def summary(f, write=True):
    ans = []
    for (model, j, mode, dx), v in f.groupby(["model", "j", "mode", "dx"]):
        parts = [("all", v)]
        if len(v.panel.unique()) > 1:
            parts += list(v.groupby("panel"))
        parts += [("source_" + k, w) for k, w in v.groupby("source")]
        for part, m in parts:
            lo = m.loc[m.lower.idxmax()]
            hi = m.loc[m.upper.idxmin()]
            ans.append(
                dict(
                    model=model,
                    system=contact(j).key,
                    j=j,
                    mode=mode,
                    dx=dx,
                    part=part,
                    n=len(m),
                    A=lo.A,
                    low=lo.lower,
                    high=hi.upper,
                    gap=lo.lower - hi.upper,
                    left=lo.id,
                    right=hi.id,
                    possible=lo.lower < hi.upper
                    if mode == "ten"
                    else lo.lower <= hi.upper,
                    inside=m.pass_nominal.sum(),
                    distance=min(lo.A - lo.lower, hi.upper - lo.A),
                )
            )
    a = pd.DataFrame(ans)
    if write:
        a.to_csv(OUT / "amplitude_intersections.csv", index=False)
    return a


def verify(f):
    base = pd.read_csv(OUT / "projection.csv")
    g = f[(f.panel != "ORNL") & (f.dx == 0) & (f["mode"] == "ten")]
    prior = {
        (v.model, str(v.id) if v.group == "eut" else "B" + str(v.id)): abs(v.error) < 10
        for v in base.itertuples()
    }
    assert len(g) > 2400
    for v in g.itertuples():
        assert prior[v.model, v.id] == v.pass_nominal, (v, prior[v.model, v.id])
    for _, v in f.groupby(["id", "model", "mode"]):
        assert len(v) == 4
        # A nominal crossing must remain possible under wider assay error unless the
        # corresponding composition interval contains unstable liquid.
        if not v.pass_nominal.iloc[0]:
            continue
        assert v.pass_nominal.all()
    print("fixed-input consistency", len(g))


def run():
    with Pool(3) as p:
        lst = p.map(chance, product(["mol", "cal", "sp"], ["pair", "rad"]))
    f = pd.DataFrame([row for rows in lst for row in rows])
    f.to_csv(OUT / "amplitude_rows.csv", index=False)
    verify(f)
    a = summary(f)
    g = a[(a.part == "all") & (a["mode"] == "ten")]
    print(g.groupby(["model", "dx"]).possible.sum().unstack())
    print(
        g[g.model == "mol_rad_S"]
        .pivot(index="system", columns="dx", values="gap")
        .round(4)
    )
    h = a[(a.model == "mol_rad_S") & (a.dx == 0)]
    print(
        h[h.part.isin(["Basin", "ledger", "ORNL", "all"])][
            [
                "system",
                "part",
                "mode",
                "n",
                "A",
                "low",
                "high",
                "left",
                "right",
                "inside",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
