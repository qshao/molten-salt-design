"""Contrast raw fluoride drops without specifying liquid or solid reference offsets."""

from kf import source, OUT, pd, np, parent, r
from drops import scan


def run():
    D = pd.read_csv(source).query("j==2")
    data = []
    for b in D.query("xLi==.25").itertuples():
        band = []
        for f in [0.0, 0.25, 0.75]:
            a = D.query("xLi==@f")
            v = a.loc[(a["T"] - b.T).abs().idxmin()]
            band.append([v.H + 70 * (b.T - v["T"]), v.sd, v.sd / np.sqrt(v.n), v["T"]])
        w = np.array([-2 / 3, 1.0, -1 / 3]) * 8
        H, U, V, T = np.array(band).T
        data.append(
            dict(
                T=b.T,
                K=T[0],
                Li75=T[2],
                contrast=w @ H,
                box=abs(w) @ U,
                SE=np.linalg.norm(w * V),
                propagated=np.linalg.norm(w * U),
                thermal=40 * abs(w) @ abs(T - b.T),
                **{
                    k: 8
                    * (
                        parent(r, k, 0.25, b.T).enthalpy
                        - parent(r, k, 0.75, b.T).enthalpy / 3
                    )
                    for k in ["mol", "sp"]
                },
            )
        )
    df = pd.DataFrame(data)
    df.to_csv(OUT / "kf_contrast.csv", index=False)
    print(df.round(1).to_string(index=False))
    print(
        "independence scenario",
        np.average(df.contrast, weights=df.SE**-2),
        1 / np.sqrt(sum(df.SE**-2)),
    )
    x = D.xLi.to_numpy()
    v = D["T"].values
    p = (71111 + 64.183 * (v - 1121.3)) * x + (74074 + 71.965 * (v - 1131.0)) * (1 - x)
    m = []
    q = []
    for model in ["mol", "sp", "ideal"]:
        h = np.array(
            [
                parent(r, model, a, t).enthalpy if a > 0 and model != "ideal" else 0.0
                for a, t in zip(x, v)
            ]
        )
        err = D.H.values - p - h
        m.append(D.assign(model=model, pure=p, heat=h, error=err))
        for group, mask in [
            ("pure", x == 0.0),
            ("mix", x > 0.0),
            ("above", x != 0.5),
            ("all", x >= 0.0),
        ]:
            for name, X in [
                ("raw", np.zeros((len(x), 0))),
                ("common", np.ones((len(x), 1))),
                ("affine", np.array([1 - x, x]).T),
            ]:
                z, d = scan(X[mask], err[mask], D.sd.values[mask])
                q.append(
                    dict(
                        model=model,
                        group=group,
                        offset=name,
                        z=z,
                        mean=np.mean(err[mask]),
                        rms=np.sqrt(np.mean(err[mask] ** 2)),
                        peak=max(abs(err[mask])),
                        K=d[0] if len(d) else None,
                        Li=d[1] if len(d) > 1 else None,
                    )
                )
    pd.concat(m).to_csv(OUT / "kf_absolute.csv", index=False)
    a = pd.DataFrame(q)
    a.to_csv(OUT / "kf_absolute_summary.csv", index=False)
    print(a.query("group=='all'").round(2).to_string(index=False))
    # Necessary Cp over interval from printed drop boxes.
    i = D.iloc[10]
    j = D.iloc[15]
    print("pair max Cp", (j.H + j.sd - i.H + i.sd) / (j["T"] - i["T"]))


if __name__ == "__main__":
    run()
