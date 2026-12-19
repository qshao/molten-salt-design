"""Published upper boundaries at the historical symbol columns, native figure coordinates."""

import numpy as np
from base29 import save, read, prior, metrics
from panels28 import AXES
from benchmark import ALL, DIXON
from portion28 import XROUND
from competition import highest

# Pixel centers in continuous image coordinates. Record manually using adjacent
# columns at crossings, markers or text. See protocol in README.md.
YPIX = {
    "6a": [273.5, 281.5, 290.5, 298.5, 324.5, 350.5, 359.5, 329.5, 299, 270.5],
    "6b": [
        399.5,
        403,
        404,
        385.5,
        367,
        350.5,
        336,
        310.5,
        289.5,
        254.5,
        227.5,
        203.5,
        182.5,
        163.5,
    ],
    "8a": [
        258.5,
        302,
        327.5,
        341,
        355,
        370.5,
        386,
        401.5,
        397,
        393,
        390.5,
        388.5,
        381.5,
        351.5,
        323.5,
    ],
    "8b": [273.5, 317, 360, 408, 408, 399.5, 394, 390.5, 389, 373.5, 343, 315],
    "10a": [427.5, 433, 403],
    "10b": [406.5, 384.5, 372.5, 345, 290],
    "10c": [801, 803.5, 800.5, 795, 792.5, 789.5, 785],
    "10d": [815.5, 813, 811.5, 805.5],
}


def main():
    marks = prior.read("iso_pixels", prior.IN)
    detail = []
    stats = []
    point = []
    for panel, yy in YPIX.items():
        obs = [r for r in marks if r["panel"] == panel and r["event"] == "upper"]
        a = AXES[panel]
        conv = (float(a["high"]) - float(a["low"])) / (float(a["y1"]) - float(a["y0"]))
        for r, y in zip(obs, yy, strict=True):

            def temp(q):
                return float(a["high"]) - (float(q) - float(a["y0"])) * conv

            u = temp(r["py"])
            p = temp(y)
            detail.append([panel, r["px"], r["py"], y, u, p, p - u, 4 * conv])
    assert len(detail) == 70
    for name in ["Dixon", *ALL]:
        for cut in ["native"] if name == "Dixon" else ["S5", "printed"]:
            cur = [
                r
                for r in read("panels")
                if r["name"] == name and (r["sys"] != "LNC" or r["cut"] == cut)
            ]
            if name == "Dixon":
                cur = [dict(panel=p[0], T=p[4], prediction=p[5]) for p in detail]
            for k in ["6", "8", "10", "all", *YPIX]:
                rows = [r for r in cur if k == "all" or r["panel"].startswith(k)]
                e = np.array([float(r["prediction"]) - float(r["T"]) for r in rows])
                stats.append(
                    [
                        name,
                        cut,
                        k,
                        len(e),
                        *metrics(e),
                        sum(abs(e) > 20),
                        sum(abs(e) > 50),
                    ]
                )
            for r, v in zip(cur, detail, strict=True):
                assert r["panel"] == v[0] and abs(float(r["T"]) - v[4]) < 1e-7
    d = read("matched")[:7]
    assert set(r["source"] for r in d) == set(DIXON)
    for label, w in [
        ("all", d),
        ("one_NKC", [r for r in d if r["source"] not in ("D8_57", "D8_58")]),
    ]:
        for name in ["Dixon", *ALL]:
            items = [
                r
                for r in read("matched")
                if r["name"] == name and r["source"] in [s["source"] for s in w]
            ]
            z = (
                [float(r["Dixon_err"]) for r in w]
                if name == "Dixon"
                else [float(r["model_err"]) for r in items if r["valid"] == "True"]
            )
            point.append(
                [
                    name,
                    label,
                    len(z),
                    len(w),
                    *(metrics(z)[::4] if len(w) == len(z) else ("", "")),
                ]
            )
    ev = []
    for r in read("score"):
        name = r["name"]
        b = ALL[name].crust("LNKC")
        rounded = highest(b.prepare(XROUND), lo=550.0, scan=True)[0]
        for src, unit, obs, p, key in [
            ("transpiration", "Pa", 0.520, 0.46, "pressure"),
            ("S6_05", "K", 660.8, 646.1, "onset"),
            ("XRD_05_low", "K", 716.0, 646.1, "onset"),
            ("XRD_05_high", "K", 792.0, 751.3, "T05"),
            ("INL_onset", "K", 651.75, 645.45, "onset"),
            ("INL_end", "K", 726.05, 743.65, "T_wt"),
        ]:
            pred = float(r[key])
            ev.append(
                [
                    name,
                    src,
                    unit,
                    obs,
                    "Tolman" if src.startswith("INL") else "Dixon",
                    p,
                    p - obs,
                    pred,
                    pred - obs,
                    rounded if key == "T_wt" else "",
                ]
            )
    save(
        "dixon_curve", "panel px marker_py curve_py T boundary error four_px_K", detail
    )
    save("compare", "model cut panel n rms bias mae top3 peak over20 over50", stats)
    save("invariants", "model set valid total rms peak", point)
    save(
        "published_events",
        "model data unit observed source literature lit_err calculated err rounded_end",
        ev,
    )


if __name__ == "__main__":
    main()
