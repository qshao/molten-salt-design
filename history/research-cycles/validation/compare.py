"""Common-ordinate retrospective comparison against published plotted curves."""

import numpy as np
import pandas as pd
from audit import HERE, OUT, DATA, ps, MODELS
from extract import INPUT
from validate_pairs import DB


def load(name):
    rows = [line.split() for line in (HERE / "inputs" / name).read_text().splitlines()]
    return {k: v for k, *v in rows}


def feed(panel, u, ratio):
    # Caption ratios, in the order of the DATA salt labels.
    p = (1 - u) / (1 + ratio)
    if panel == "6a":
        return np.array([p, u, ratio * p])
    if panel == "6b":
        return np.array([ratio * p, u, p])
    if panel == "8b":
        return np.array([p, ratio * p, u])
    if panel in ["10c", "10d"]:
        return np.array([ratio, 1 - ratio - u, u])
    return np.array([u, ratio * p, p])


def match():
    pixels = pd.read_csv(INPUT / "iso_pixels.csv").query('event=="upper"')
    axes = pd.read_csv(INPUT / "iso_axes.csv").set_index("panel")
    traces = load("lines.txt")
    guides = load("guides.txt")
    rows = []
    for k, values in traces.items():
        a = axes.loc[k]
        dk = (a.high - a.low) / (a.y1 - a.y0)
        xr, yr = np.transpose([list(map(float, v.split(","))) for v in guides[k]])
        for r, line in zip(
            pixels[pixels.panel == k].itertuples(), map(float, values), strict=True
        ):
            t = a.high - (r.py - a.y0) * dk
            (idx,) = DB.index[(DB.source == k) & (abs(DB.T_K - t) < 1e-7)]
            assert abs(DATA[idx].t - t) < 1e-7
            m = DB.loc[idx]
            slope = max(abs(np.diff(np.interp(r.px + np.arange(-3, 4), xr, yr))))
            row = dict(
                id=idx,
                panel=k,
                px=r.px,
                py=r.py,
                line_y=line,
                T_K=t,
                K_px=dk,
                Dixon=(r.py - line) * dk,
                Dixon_stress=(4 + 2 * slope) * dk,
            )

            def x(offset):
                return feed(k, (r.px + offset - a.x0) * a.span / (a.x1 - a.x0), a.ratio)

            row["caption_feed"] = "/".join(f"{v:.8f}" for v in x(0))
            row["feed_delta"] = max(abs(x(0) - DATA[idx].x))
            for model in ("study38", "SP"):

                def pred(dx):
                    return ps.predict(MODELS[model], a.sys, "F", x(dx), t)

                base = pred(0)
                row[model] = base["error_K"]
                row[model + "_phase"] = base["phase"]
                row[model + "_stress"] = 2 * dk + max(
                    abs(pred(dx)["error_K"] - row[model]) for dx in (-2, -1, 1, 2)
                )
                row[model + "_archive"] = m[model + "_error_K"]
                if k not in ("6a", "6b"):
                    assert (
                        row["feed_delta"] < 1e-8
                        and abs(row[model] - row[model + "_archive"]) < 1e-6
                    )
            rows.append(row)
    df = pd.DataFrame(rows)
    assert len(df) == df.id.nunique() == 70
    return df


def scores(df):
    rows = []
    groups = {k: g for k, g in df.groupby("panel", sort=False)}
    groups.update(
        {
            "Fig8": df[df.panel.str.startswith("8")],
            "Fig10": df[df.panel.str.startswith("10")],
            "primary": df[~df.panel.isin(["6a", "6b", "10d"])],
            "Figs8+10": df[~df.panel.str.startswith("6")],
            "all_caption": df,
            "all_archive": df,
        }
    )
    for key, g in groups.items():
        for m in ("study38", "SP", "Dixon"):
            archive = key == "all_archive" and m != "Dixon"
            e = g[m + "_archive" if archive else m].abs()
            w = g[m + "_stress"] if not archive else e * np.nan
            lo = (e - w).clip(lower=0)
            hi = e + w

            def rms(v):
                return np.sqrt(np.mean(v**2))

            rows.append(
                dict(
                    panel=key,
                    model=m,
                    n=len(e),
                    rms=rms(e),
                    peak=e.max(),
                    passes=sum(e < 10),
                    worst=g.loc[e.idxmax(), "id"],
                    rms_low=rms(lo),
                    rms_high=rms(hi),
                    peak_low=lo.max(),
                    peak_high=hi.max(),
                    passes_low=sum(hi < 10) if not archive else None,
                    passes_high=sum(lo < 10) if not archive else None,
                )
            )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    df = match()
    df.to_csv(OUT / "matched.csv", index=False)
    stats = scores(df)
    stats.to_csv(OUT / "scores.csv", index=False)
    print(stats.iloc[24:].round(2).to_string(index=False))
