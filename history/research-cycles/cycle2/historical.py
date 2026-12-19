"""Compare lower and upper marks in two reports. All locators in ARCHIVE.md."""

from functools import lru_cache
import numpy as np
from scipy.optimize import root, brentq
from context41 import DATA, OUT, MODEL, sp, save, drives

# ORNL-1170 fig 10.2. Left and right y calibrations at 400 and 900 C.
# Nominal mole fractions assigned from the x-axis grid, separately from pixels.
OLD = [
    (0.20, 391, 478, 391, 710),
    (0.25, 446, 526, 446, 710),
    (0.285, 485, 565, 485, 707),
    (0.35, 554, 620, 554, 702),
    (0.40, 608, 677, 609, 702),
    (0.46, 674, 687, 673, 708),
    (0.50, 717, 635, 716, 709),
    (0.62, 845, 537, 844, 710),
    (0.67, 900, 480, 899, 710),
    (0.70, 929, 451, 929, 707),
    (0.80, 1038, 401, 1038, 706),
    (0.867, 1109, 363, 1112, 710),
]
# ORNL-2548 fig 3.3. 0.40 and 0.45 each have only a near-horizontal mark.
NEW = [
    (0.20, 431, 488, 429, 904),
    (0.25, 520, 564, 521, 905),
    (0.30, 611, 644, 610, 888),
    (0.35, 701, 724, 701, 885),
    (0.40, None, None, 792, 892),
    (0.45, None, None, 882, 887),
    (0.50, 972, 792, 973, 890),
    (0.55, 1062, 658, 1063, 883),
    (0.60, 1153, 541, 1154, 883),
    (0.65, 1243, 465, 1246, 884),
    (0.70, 1334, 407, 1335, 882),
]
REFS = {"study38": MODEL, "SP": sp}
PANELS = {
    "1170": (OLD, (175.0, 1254.0, 777.0, 774.0, 244.0, 242.0, 400, 900)),
    "2548": (NEW, (68.0, 1335.0, 1025.0, 1022.0, 114.0, 112.0, 400, 900)),
}


def decode(p, q, cal):
    left, right, b1, b2, t1, t2, lo, hi = cal
    x = (p - left) / (right - left)
    if right == 1335:
        x *= 0.7
    bottom = b1 + (b2 - b1) * (p - left) / (right - left)
    top = t1 + (t2 - t1) * (p - left) / (right - left)
    return x, 273.15 + lo + (hi - lo) * (bottom - q) / (bottom - top)


@lru_cache(None)
def contacts(m, compound):
    out = {}
    for c in ["R", "L"]:

        def residual(z):
            x, t = z
            mu = m("LR", "F", np.array([x, 1 - x]), t)
            d = drives("LR", "F", mu, t)
            return d[c], d["LR"] if compound else d["L"] - d["R"]

        fit = root(residual, [0.46, 740.0])
        assert max(abs(fit.fun)) < 1.0e-4
        x, t = fit.x
        d = drives("LR", "F", m("LR", "F", np.array([x, 1 - x]), t), t)
        assert max(d[k] for k in d if compound or k != "LR") < 1.0e-4
        out[c] = x, t, d["LR"]
    assert out["R"][0] <= out["L"][0] + 1.0e-9 < 0.50
    return out


@lru_cache(None)
def predict(m, compound, x, side):
    if side == "lower":
        # Limiting solidus at the stoichiometric point is the peritectic.
        r = "L" if x >= 0.5 else "R"
        return contacts(m, compound)[r][1], r + "+LR" if compound else "L+R"
    v = np.array([x, 1 - x])

    def drive(t):
        d = drives("LR", "F", m("LR", "F", v, t), t)
        return max((d[k], k) for k in d if compound or k != "LR")

    t = brentq(lambda t: drive(t)[0], 500.0, 1250.0)
    return t, drive(t)[1]


def observations():
    for archive, (data, cal) in PANELS.items():
        for x, u, v, p, q in data:
            for side, i, j in [("upper", u, v), ("lower", p, q)]:
                if i is None:
                    continue
                xdot, t = decode(i, j, cal)
                assert abs(xdot - x) < 0.004
                yield dict(
                    source=archive,
                    side=side,
                    pixel_x=i,
                    pixel_y=j,
                    x=x,
                    x_read=xdot,
                    T_K=t,
                )
    for i in range(432, 441):
        b = DATA[i]
        yield dict(
            source="SP39",
            side="upper",
            pixel_x="",
            pixel_y="",
            x=round(b.x[0] * 20) / 20,
            x_read=b.x[0],
            T_K=b.t,
        )


def replay():
    data = list(observations())
    save(OUT / "archive_marks.csv", data)
    scores = []
    rows = []
    inv = []
    for name, m in REFS.items():
        for use in (True, False):
            label = dict(liquid=name, solids="compound" if use else "simple")
            for c, (x, t, drive) in contacts(m, use).items():
                if not use and c == "L":
                    continue
                event = "peritectic" if c == "L" else "eutectic"
                inv.append(
                    dict(
                        **label,
                        event=event,
                        x=x,
                        T_K=t,
                        dx_pp=100 * (x - (0.47 if c == "L" else 0.44)),
                        error_K=t - (748.15 if c == "L" else 743.15),
                        LR_drive=drive,
                    )
                )
            for b in data:
                x = b["x_read"]
                side = b["side"]
                val, ph = predict(m, use, x, side)
                errs = []
                for dx in [-0.004, 0, 0.004]:
                    xx = x + dx
                    if abs(x - 0.5) < 0.004 and dx == 0:
                        xx = 0.5
                    e = predict(m, use, xx, side)[0] - b["T_K"]
                    errs.append(e)
                rows.append(
                    dict(
                        **label,
                        **b,
                        phase=ph,
                        predicted=val,
                        error_K=val - b["T_K"],
                        nominal_K=predict(m, use, b["x"], side)[0] - b["T_K"],
                        shifted_min=min(errs),
                        shifted_max=max(errs),
                    )
                )
            for src, side in sorted({(d["source"], d["side"]) for d in data}):
                cut = [
                    r
                    for r in rows
                    if r["source"] == src
                    and r["side"] == side
                    and all(r[k] == v for k, v in label.items())
                ]
                e = np.array([r["error_K"] for r in cut])
                en = np.array([r["nominal_K"] for r in cut])
                scores.append(
                    dict(
                        **label,
                        source=src,
                        side=side,
                        n=len(e),
                        rms=np.sqrt(np.mean(e**2)),
                        maximum=max(abs(e)),
                        below10=sum(abs(e) < 10),
                        nominal_rms=np.sqrt(np.mean(en**2)),
                        nominal_peak=max(abs(en)),
                        nominal_below10=sum(abs(en) < 10),
                    )
                )
    save(OUT / "archive_contacts.csv", inv)
    save(OUT / "archive_replay.csv", rows)
    save(OUT / "archive_scores.csv", scores)
    matched = []
    for side in ("upper", "lower"):
        panel = {(r["source"], r["x"]): r for r in data if r["side"] == side}
        for x in sorted({r["x"] for r in data}):
            for s, t in [("1170", "2548"), ("2548", "SP39")]:
                if (s, x) not in panel or (t, x) not in panel:
                    continue
                a = panel[s, x]
                b = panel[t, x]
                matched.append(
                    dict(
                        side=side,
                        x=x,
                        source_a=s,
                        source_b=t,
                        delta_x=b["x_read"] - a["x_read"],
                        T_a=a["T_K"],
                        T_b=b["T_K"],
                        diff=b["T_K"] - a["T_K"],
                        floor_K=abs(b["T_K"] - a["T_K"]) / 2,
                    )
                )
    save(OUT / "archive_pairs.csv", matched)
    return scores, matched


if __name__ == "__main__":
    scores, pairs = replay()
    for r in scores:
        print(*(round(q, 2) if isinstance(q, float) else q for q in r.values()))
    for r in pairs:
        if r["side"] == "upper":
            print(*(round(q, 3) if isinstance(q, float) else q for q in r.values()))
