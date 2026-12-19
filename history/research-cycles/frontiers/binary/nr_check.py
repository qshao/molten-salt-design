"""Independent feed extraction, event qualifications and cross-source trials."""

from edge_contact import c, OUT, HERE, np, pd, R, contact, brentq
from link_law import library, invert_pair, pair
from itertools import product


def extract():
    rows = []
    for row in pd.read_csv(HERE / "nr_symbols.csv").itertuples(index=False):
        values = {}
        for px in [0, 2, 4]:
            d = 2 if px else 0
            x = []
            temp = []
            for a, b, g, h, j, k in product(
                [-px, px], [-d, d], [-d, d], [-px, px], [-d, d], [-d, d]
            ):
                v = np.clip((row.px + a - 45.5 - b) / (1161 + g - 45.5 - b), 0.0, 1.0)
                top = 59 - 4 * v + j
                bottom = 843 - 3 * v + k
                t = 1273.15 - 350 * (row.py + h - top) / (bottom - top)
                x.append(1 - v)
                temp.append(t)
            if px == 0:
                values.update(x=x[0], observed=temp[0])
            else:
                values.update(
                    {
                        f"lowT{px}": min(temp),
                        f"highT{px}": max(temp),
                        f"lowX{px}": min(x),
                        f"highX{px}": max(x),
                    }
                )
        rows.append(dict(**row._asdict(), **values))
    z = pd.DataFrame(rows)
    z.to_csv(OUT / "nr_readings.csv", index=False)
    return z


def prior():
    return pd.DataFrame(
        [
            dict(
                id=str(i),
                style="SP24",
                role="Holm",
                x=c.DATA[i].x[0],
                observed=c.DATA[i].t,
            )
            for i in range(441, 450)
        ]
    )


def temperature(m, r, x):
    if hasattr(m, "d"):

        def D(t):
            f = pair(r, m.d, m.law, x, t)
            mu = f.mu(x) + R * t * np.log([x, 1 - x])
            d = c.ps.drives("NR", "F", mu, t)
            return max((v, k) for k, v in d.items())

        t = brentq(lambda v: D(v)[0], 400.0, 1550.0)
        return t, D(t)[1]
    return c.tr.upper(m, "NR", "F", np.array([x, 1 - x]))


def run():
    f = extract()
    x = pd.concat(
        [prior(), f[f.role.isin(["upper", "near", "extra", "contact"])]],
        ignore_index=True,
    )
    models = {**c.ps.controls(), **library()}
    rows = []
    for k, m in models.items():
        for label, T in (
            [("Holm", 940.15), ("ORNL", 948.15), ("early", 917.15)]
            if hasattr(m, "d")
            else [("control", 0.0)]
        ):
            r = contact(507, T - 940.15) if label != "control" else contact(507)
            if label != "control":
                e, _, ok = invert_pair(r, m.d)
                assert ok
            for v in x.itertuples():
                t, s = temperature(m, r, v.x)
                rec = dict(
                    model=k,
                    supplied=label,
                    id=v.id,
                    role=v.role,
                    style=v.style,
                    x=v.x,
                    obs=v.observed,
                    pred=t,
                    phase=s,
                    error=t - v.observed,
                )
                if v.role != "Holm":
                    for px in [2, 4]:
                        lo = getattr(v, f"lowX{px}")
                        hi = getattr(v, f"highX{px}")
                        ys = [temperature(m, r, w)[0] for w in [lo, hi]]
                        if label != "control" and lo < e < hi:
                            ys.append(T)
                        # lower estimate valid if no phase turnover in between.
                        rec[f"minerr{px}"] = max(
                            0.0,
                            min(ys) - getattr(v, f"highT{px}"),
                            getattr(v, f"lowT{px}") - max(ys),
                        )
                rows.append(rec)
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "nr_comparison.csv", index=False)
    rec = []
    for (k, h), a in d.groupby(["model", "supplied"]):
        for group in [
            "Holm",
            "upper",
            "open",
            "filled",
            "expanded",
            "plus_extra",
            "all_upper",
        ]:
            r = a[
                a.role.isin(
                    {
                        "Holm": ["Holm"],
                        "upper": ["upper"],
                        "expanded": ["upper", "near"],
                        "plus_extra": ["upper", "near", "extra"],
                        "all_upper": ["Holm", "upper"],
                    }.get(group, ["upper"])
                )
            ]
            if group in ("open", "filled"):
                r = r[r["style"] == group]
            y = r.error.abs()
            rec.append(
                dict(
                    model=k,
                    supplied=h,
                    group=group,
                    n=len(r),
                    rms=np.mean(y * y) ** 0.5,
                    peak=y.max(),
                    worst=r.id.loc[y.idxmax()],
                    below10=sum(y < 10),
                    optimistic2=r.minerr2.fillna(y).max(),
                    optimistic4=r.minerr4.fillna(y).max(),
                )
            )
    g = pd.DataFrame(rec)
    g.to_csv(OUT / "nr_scores.csv", index=False)
    print(
        g[
            g.model.isin(["study38", "SP", "pair1_S", "pair2_H", "pair6_M"])
            & g.group.isin(["Holm", "upper"])
        ]
        .round(2)
        .to_string(index=False)
    )
    print(
        d[(d.model == "pair1_S") & (d.supplied == "Holm") & (d.role != "Holm")]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
