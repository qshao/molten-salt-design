"""Phase-identity tests independent of the project's liquidus temperature errors."""

from fractions import Fraction as F
import numpy as np
from context42 import INPUT, DATA, OUT, read, save, tables


def plot():
    a = {r["panel"]: r for r in read(INPUT / "iso_axes.csv")}
    rows = []
    for p in read(INPUT / "iso_pixels.csv"):
        label = p["panel"]
        if label not in ("6a", "6b"):
            continue
        c = a[label]
        x0, x1, y0, y1, h, l, span = map(
            F, [c[k] for k in ["x0", "x1", "y0", "y1", "high", "low", "span"]]
        )
        x = span * (F(p["px"]) - x0) / (x1 - x0)
        t = h - (h - l) * (F(p["py"]) - y0) / (y1 - y0)
        rows.append(
            dict(
                **p,
                na=float(x),
                T=float(t),
                dx_px=float(span / (x1 - x0)),
                K_px=float((h - l) / (y1 - y0)),
            )
        )
    save(OUT / "figure6.csv", rows)
    for p in rows:
        if p["event"] != "upper" or p["px"] in ["478", "881.5"]:
            print(p)
    A, B = [p for p in rows if p["panel"] == "6a" and p["event"] in ("DSC", "extra")]
    assert abs(A["T"] - B["T"]) > 55
    x = next(r for r in rows if r["panel"] == "6b" and r["px"] == "881.5")
    assert abs(x["T"] - DATA[713].t) < 1.0e-8


def labels():
    # On the low-T triangle, any CsF excess over lithium can be taken by
    # CsF. Positive Li excess over Cs requires Li-bearing NaF, or a new phase.
    rows = []
    for case, r, n in [
        ("6b printed", F("1.85"), F(".40")),
        ("6b reversed", 1 / F("1.85"), F(".40")),
        ("6b S5", F(21, 39), F(".40")),
        ("6b swapped", F(39, 21), F(".40")),
        ("6a printed", 1 / F(".887"), F(".14")),
        ("6a S5", F(456, 404), F(".14")),
    ]:
        c = (1 - n) / (1 + r)
        l = 1 - n - c
        u = max(F(0), l - c)
        min_frac = u / (u + n)
        delta = (r - 1) / (1 + r)
        cap = F(".085")
        critical = max(F(0), delta) / (max(F(0), delta) + cap / (1 - cap))
        rows.append(
            dict(
                case=case,
                Li_Cs=float(r),
                N=float(n),
                L=float(l),
                C=float(c),
                L0=float(r / (1 + r)),
                Li_excess=float(l - c),
                min_Li_in_NaF=float(min_frac),
                min_Na_feed_at_cap=float(critical),
                feasible_at_0=int(r <= 1),
                feasible_at_feed=int(min_frac <= cap),
            )
        )
    save(OUT / "isopleth.csv", rows)
    for r in rows:
        print(r["case"], r["L0"], r["min_Li_in_NaF"], r["min_Na_feed_at_cap"])


def comparison():
    # Calibrated relative to the entire page-15 ternary triangle:
    # base corners (138,1011) and (1214,1011), apex (676,85).
    # Read the upper Na-rich contours on a vertical through the specified composition.
    rows = []
    for feed, n, l, ix, y_a, y_b, t1, t2 in [
        ("S5a", 0.14, 0.456, 704, 877, 838, 800, 850),
        ("S5b", 0.40, 0.21, 580, 681, 601, 1000, 1050),
        ("S5b swapped", 0.40, 0.39, 772, 641, 556, 1000, 1050),
    ]:
        x = 138 + 1076 * l + 538 * n
        y = 1011 - 926 * n
        assert abs(x - ix) < 2
        amt = (y_a - y) / (y_a - y_b)
        assert -0.15 < amt < 1
        rows.append(
            dict(
                feed=feed,
                x_pixel=x,
                y_pixel=y,
                read_column=ix,
                lower_pixel=y_a,
                hotter_pixel=y_b,
                lower_K=t1,
                upper_K=t2,
                linear_estimate_K=t1 + (t2 - t1) * amt,
                signed_pixel_clearance=min(y_a - y, y - y_b),
            )
        )
    save(OUT / "projection.csv", rows)
    print(rows)


def audit():
    for i, s, a, x, t, w, f, mode, tab, old in tables():
        if f == "Dixon" and tab == "S5":
            assert not np.isfinite(w)
            if i == "13":
                assert tuple(x) == (0.456, 0.14, 0.404) and t == 740.4
            else:
                assert tuple(x) == (0.21, 0.40, 0.39) and (i, t) in [
                    ("D17", 1037.3),
                    ("D18", 1040.6),
                ]
    plot()
    labels()
    comparison()


if __name__ == "__main__":
    audit()
