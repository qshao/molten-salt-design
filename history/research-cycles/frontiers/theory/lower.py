"""Independent numerical assessment of unscored NaF-KF-CsF thermal bands."""

import numpy as np
import pandas as pd
from scipy.special import softmax
from scipy.optimize import root as find_root, brentq
from base import HERE, OUT, MODELS, N, activity, R, d, states, root, solid_u
from parent_sign import recipe


def records():
    folder = OUT.parents[2] / "mathematical-thermodynamics" / "overlap36" / "inputs"
    frames = pd.read_csv(folder / "iso_axes.csv").set_index("panel")
    old = pd.read_csv(folder / "iso_pixels.csv")
    old = old[old.panel.isin(["10a", "10b"]) & (old.event != "upper")].copy()
    old["band"] = old.event.map({"lower": "low", "ambiguous": "unresolved"})
    old["note"] = "archive"
    tab = pd.concat(
        [old.drop(columns="event"), pd.read_csv(HERE / "low_markers.csv")],
        ignore_index=True,
    )
    for i, r in tab.iterrows():
        a = frames.loc[r.panel]
        t = a.low + (a.y1 - r.py) * (a.high - a.low) / (a.y1 - a.y0)
        x = (r.px - a.x0) * a.span / (a.x1 - a.x0)
        if a.cut == "N":
            n = a.ratio
            v = 1 - x / (1 - n)
        else:
            n = x
            v = a.ratio / (1 + a.ratio)
        yield dict(
            j=i,
            panel=r.panel,
            source=56 if r.panel in ("10a", "10c") else 57,
            px=r.px,
            py=r.py,
            band=r.band,
            note=r.note,
            Na=n,
            K=(1 - n) * v,
            Cs=(1 - n) * (1 - v),
            v=v,
            obs=t,
        )


def allsolid(v, T, H=10448, cap=0.25):
    u = min(0.05, np.exp(-24770 / (R * T)))
    k = np.log1p(-u) + u * (np.log(u) + 24770 / (R * T)) / (1 - u)
    z = min(cap, np.exp(k - H / (R * T)))
    if v >= z:
        c = np.log1p(-z) + z * (np.log(z) - k + H / (R * T)) / (1 - z)
        return np.array([0.0, k, c]), u, z, "triangle"
    return np.array([0.0, np.log(v) + H / (R * T), np.log1p(-v)]), u, z, "pair"


def levels(r, model):
    x = np.array([r[k] for k in ["Na", "K", "Cs"]])
    v = r["v"]
    assert min(x) > 0 and abs(x.sum() - 1) < 1e-13

    def param(a):
        y = softmax([*a[:2], 0.0])
        T = a[2]
        s, u, z, zone = allsolid(v, T)
        return y, T, s, u, z, zone

    def F(a):
        y, T, s, u, z, zone = param(a)
        return activity(N, y, T, model) + d(N, T) - s

    seed = np.array([0.2, max(v, 0.01) * 0.77, 0.8 - max(v, 0.01) * 0.77])
    res = find_root(F, np.r_[np.log(seed[:2] / seed[2]), 850.0], tol=1e-11)
    assert max(abs(F(res.x))) < 1.0e-9
    y, T, s, u, z, zone = param(res.x)
    if zone == "triangle":
        b = x[2] / (1 - z)
        a = (x[1] - z * b) / (1 - u)
        e = y[2] / (1 - z)
        f = (y[1] - z * e) / (1 - u)
        assert min(a, b, x[0] - a * u, f, e, y[0] - f * u) > 0
        fraction = min(a / f, b / e, (x[0] - a * u) / (y[0] - f * u))
    else:
        fraction = 0
    drive = states(N, T, activity(N, y, T, model))
    assert (
        max(
            abs(drive[k])
            for k in (["N", "KC", "NK"] if zone == "triangle" else ["N", "KC"])
        )
        < 1e-9
    )
    assert max(drive.values()) < 1e-9
    # When NaF is the only crystal the K/Cs ratio is constant.
    # Following that ray until a second solid appears never uses a lower
    # reading to decide whether the second solid is K-rich or Cs-rich.
    top, first = root(N, x, np.zeros(3), model)
    assert first == "N" or r["panel"] in ("10a", "10b")

    def assemblage(c):
        a = np.array([c, (1 - c) * v, (1 - c) * (1 - v)])
        Tn = brentq(lambda t: activity(N, a, t, model)[0] + d(N, t)[0], 550, 1400)
        dr = states(N, Tn, activity(N, a, Tn, model))
        dr.pop("N")
        return Tn, max(dr.values()), max(dr, key=dr.get)

    mid, other, fmid, yny = np.nan, "", np.nan, np.nan
    if first == "N":
        left = 0.14
        assert assemblage(left)[1] > 0 and assemblage(x[0])[1] < 0
        c = brentq(lambda c: assemblage(c)[1], left, x[0])
        mid, val, other = assemblage(c)
        assert abs(val) < 1e-9 and mid >= T - 1.0e-6 and top > mid
        fmid = (1 - x[0]) / (1 - c)
        yny = c
        assert 0 < fmid < 1
    calc = {"low": T, "middle": mid, "unresolved": np.nan}[r["band"]]
    return dict(
        model=model,
        **r,
        zone=zone,
        z=z,
        low=T,
        first_Na=y[0],
        first_K=y[1],
        first_Cs=y[2],
        melt=fraction,
        middle=mid,
        other=other,
        mid_melt=fmid,
        mid_Na=yny,
        top=top,
        first=first,
        calc=calc,
        err=calc - r["obs"],
    )


def run():
    src = list(records())
    rows = [levels(r, model) for r in src for model in MODELS]
    df = pd.DataFrame(rows)
    pd.DataFrame(src).to_csv(OUT / "low_symbols.csv", index=False)
    df.to_csv(OUT / "low_predictions.csv", index=False)
    print(
        df[df.model == "study38"][
            [
                "j",
                "panel",
                "band",
                "v",
                "obs",
                "zone",
                "low",
                "middle",
                "other",
                "top",
                "err",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    e = df.dropna(subset=["err"]).copy()
    e["square"] = e.err**2
    e["abs"] = abs(e.err)
    e["strict"] = e["abs"] < 10
    print(
        e.groupby(["model", "panel", "band"])
        .agg(
            n=("j", "size"),
            rms=("square", lambda x: np.sqrt(x.mean())),
            peak=("abs", "max"),
            passed=("strict", "sum"),
        )
        .round(3)
    )


if __name__ == "__main__":
    run()
