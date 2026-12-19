"""Cross-series transfers for the subset chosen on the first source."""

from every import P, r, OUT, pd, np, certificate, json
from local import listing, tm, control
from check_every import points, F, check
from assay import base
from scipy.interpolate import PchipInterpolator


def run():
    keep = [w for w in P if w.id in base]
    targets = [v for v in listing(7) if v.source != "Basin"]
    assert len(targets) == 21
    z = [certificate(keep, v, 24) for v in targets]
    (OUT / "across.json").write_text(json.dumps(z))
    points.update({w.id: (F(str(w.x)), F(str(w.t))) for w in targets})
    data = [check(q, True) for q in json.loads(json.dumps(z), parse_float=F)]
    xp = np.r_[0, [u.x for u in keep[::-1]], 1]
    yp = np.r_[tm(r, 0), [u.t for u in keep[::-1]], tm(r, 1)]
    f = PchipInterpolator(xp, yp)
    print(control(r, 0.50))
    for row, v in zip(data, targets):
        assert row["target"] == v.id
        row.update(source=v.source, linear=np.interp(v.x, xp, yp), PCHIP=f(v.x).item())
        for key, (val, _) in control(r, v.x).items():
            row[key] = val
            row[key + "_resid"] = val + np.interp(
                v.x,
                xp,
                np.r_[0, [a.t - control(r, a.x)[key][0] for a in keep[::-1]], 0],
            )
    d = pd.DataFrame(data)
    d.to_csv(OUT / "across.csv", index=False)
    scores = []
    for source, a in [("all", d), *list(d.groupby("source"))]:
        for key in [
            "forecast",
            "linear",
            "PCHIP",
            "study38",
            "SP",
            "study38_resid",
            "SP_resid",
        ]:
            e = abs(a[key] - a.obs)
            scores.append(
                dict(
                    source=source,
                    model=key,
                    n=len(e),
                    rms=np.sqrt((e**2).mean()),
                    worst=e.max(),
                    strict=sum(e < 10),
                    bias=(a[key] - a.obs).mean(),
                )
            )
    t = pd.DataFrame(scores)
    t.to_csv(OUT / "across_scores.csv", index=False)
    print(t.round(2).to_string(index=False))


if __name__ == "__main__":
    run()
