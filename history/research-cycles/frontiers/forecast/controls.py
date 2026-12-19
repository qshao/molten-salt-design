"""Same-information comparisons for retrospective subset reconstruction."""

from local import OUT, np, pd, contact, tm
from scipy.interpolate import PchipInterpolator, CubicSpline
import json


def run():
    full = (
        pd.read_csv(OUT / "unknown.csv.gz")
        .query("source=='Basin' & model=='cal' & L==24 & tol==2 & how=='same'")
        .sort_values("x")
    )
    assert len(full) == 14
    pure = [tm(contact(7), s) for s in (0, 1)]
    data = []

    def score(name, train, h):
        a = full[full.target.isin(train)]
        b = full[~full.target.isin(train)]
        xp = np.r_[0, a.x, 1]
        yp = np.r_[pure[0], a.obs, pure[1]]
        vals = {u.target: u.forecast for u in h.itertuples()}
        pred = {"bounds": [vals[i] for i in b.target], "linear": np.interp(b.x, xp, yp)}
        for model in ("study38", "SP"):
            pred[model] = b[model].to_numpy()
            pred[model + "_resid"] = pred[model] + np.interp(
                b.x, xp, np.r_[0, a.obs - a[model], 0]
            )
        turns = {}
        for label, f in [
            ("PCHIP", PchipInterpolator(xp, yp)),
            ("natural", CubicSpline(xp, yp, bc_type="natural")),
        ]:
            pred[label] = f(b.x)
            roots = f.derivative().roots(extrapolate=False)
            turns[label] = len(np.unique(np.round(roots[(roots > 0) & (roots < 1)], 9)))
        for model, z in pred.items():
            for r, v in zip(b.itertuples(), z):
                data.append(
                    dict(
                        panel=name,
                        model=model,
                        target=r.target,
                        x=r.x,
                        n=len(a),
                        obs=r.obs,
                        estimate=v,
                        error=v - r.obs,
                        stationary=turns.get(model, None),
                    )
                )

    d = pd.read_csv(OUT / "assay_checked.csv")
    for i, r in enumerate(pd.read_csv(OUT / "design_complete.csv").itertuples()):
        from check_every import check, F

        proofs = json.loads((OUT / "design_other.json").read_text(), parse_float=F)[
            "upper"
        ][i]
        h = pd.DataFrame([check(z, True) for z in proofs])
        assert proofs[0]["train"] == r.train.split()
        score("set" + str(i + 1), r.train.split(), h)
    h = pd.read_csv(OUT / "every_checked.csv").query("L==24")
    for key in h.target:
        score("omit", [i for i in full.target if i != key], h)
    for dx, add in [(0.0004, ""), (0.0005, " B6"), (0.001, " B8")]:
        ids = "B3 B4 B7 B10 B11 B12 B13" + add
        score(str(dx), ids.split(), d[(d.ids == ids) & (d.delta == dx)])
    a = pd.DataFrame(data)
    a.to_csv(OUT / "controls.csv", index=False)
    out = []
    for (name, model), g in a.groupby(["panel", "model"]):
        e = abs(g.error)
        out.append(
            dict(
                panel=name,
                model=model,
                n=len(e),
                rms=np.sqrt((e**2).mean()),
                worst=e.max(),
                strict=(e < 10).sum(),
                inside=(e <= 2).sum(),
                outside=max(0, e.max() - 2),
                max_stationary=g.stationary.max(),
            )
        )
    z = pd.DataFrame(out)
    z.to_csv(OUT / "control_scores.csv", index=False)
    print(z.query("panel in ['omit','set1','0.001']").round(3).to_string(index=False))


if __name__ == "__main__":
    run()
