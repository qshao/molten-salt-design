"""Eight historical sections. Treat axis and label ambiguities as separate scenarios."""

from itertools import product
from dataclasses import replace
import numpy as np
from base28 import save, IN, read, metrics, SCORE
from transfer28 import Trial
from assembly import METHODS
from competition import highest

CUTS = ("printed", "reversed", "S5", "swapped")
AXES = {r["panel"]: r for r in read("iso_axes", IN)}


def section(p, z, scenario="printed"):
    a = AXES[p]
    cut, ratio = a["cut"], float(a["ratio"])
    if p.startswith("6"):
        if scenario == "S5":
            cut = "CL"
            ratio = 0.404 / 0.456 if p == "6a" else 0.39 / 0.21
        elif scenario == "reversed":
            ratio = 1.0 / ratio
        elif scenario == "swapped":
            cut = "CL"
            ratio = 1.85 if p == "6a" else 0.887
    if cut == "N":
        return np.stack((np.full_like(z, ratio), 1 - ratio - z, z), axis=-1)
    return np.stack(
        [
            (1 - z) * ratio / (1 + ratio)
            if u == cut[0]
            else (1 - z) / (1 + ratio)
            if u == cut[1]
            else z
            for u in a["sys"]
        ],
        axis=-1,
    )


def value(z, low, h, w):
    v = float(z)
    a = np.array(
        [
            (v + i - low - j) / (h + k - low - j)
            for i, j, k in product((-w, w), repeat=3)
        ]
    )
    return np.r_[(v - low) / (h - low), a.min(), a.max()]


def pixels():
    for row in read("iso_pixels", IN):
        p = row["panel"]
        a = AXES[p]
        x0, x1, span, y0, y1, hi, lo = [
            float(a[k]) for k in "x0 x1 span y0 y1 high low".split()
        ]
        zz = span * value(row["px"], x0, x1, 2.0)
        y, low, h = lo + (hi - lo) * value(row["py"], y1, y0, 2.0)
        for case in CUTS if p.startswith("6") else ["printed"]:
            x = section(p, zz, case)
            yield [p, a["sys"], case, row["event"], *zz, y, low, h, *x[0], *x[1], *x[2]]


def tests():
    yield Trial("old", "root", size="classic"), "kohler"
    for law in ("root", "vector", "legacy"):
        for r in ("off", "born", "all:born:4", "large:optical:6", "screen"):
            for method in METHODS if law == "root" else ("kohler",):
                yield Trial(law, law, response=r), method
    for size in ("common", "bridge", "compact", "flat"):
        for r in ("off", "born", "large:optical:6", "all:born:4"):
            for method in (
                METHODS if r == "large:optical:6" and size == "common" else ["kohler"]
            ):
                q = Trial(
                    "static" if size == "flat" else "root",
                    "root",
                    size=size,
                    host=size != "compact",
                    response=r,
                )
                yield q, method
                if method == "kohler" and r == "large:optical:6":
                    for label, t in [
                        ("D", dict(reference="D")),
                        ("Dfull", dict(reference="D", middle="D")),
                        ("joint", dict(ss="joint")),
                        ("ps", dict(middle="PS")),
                    ]:
                        yield replace(q, label=label, **t), method
    for label, t in [
        ("D", dict(reference="D")),
        ("Dfull", dict(reference="D", middle="D")),
        ("joint", dict(ss="joint")),
        ("ps", dict(middle="PS")),
        ("NA", dict(nc="SP_opposed_screen")),
        ("N0", dict(nc="zero_trans_screen")),
    ]:
        yield Trial(label, "root", **t), "kohler"


def arrays(rows):
    x = np.array([a[10:] for a in rows]).reshape((-1, 3, 3))
    y = np.array([a[7:10] for a in rows])
    lab = np.array([a[:4] for a in rows])
    return x, y, lab


def evaluate(c, x, y, lab):
    # Offsets at the center and two pixel corners in composition. No global envelope claim.
    t, j, s, h = highest(c.prepare(x), lo=550.0, scan=False)
    z = t[:, 0] - y[:, 0]
    shrink = np.maximum.reduce(
        [np.zeros(len(t)), t.min(axis=1) - y[:, 2], y[:, 1] - t.max(axis=1)]
    )
    return t, [c.phases[i] for i in j[:, 0]], z, shrink


def main():
    a = list(pixels())
    save(
        "isopleths", "panel sys cut type axis lo hi y yl yh a b c al bl cl ah bh ch", a
    )
    vals = []
    raw = []
    grouped = []
    data = {
        k: arrays([r for r in a if r[1] == k and r[3] in ("upper", "DSC", "extra")])
        for k in ("LNC", "LKC", "NKC")
    }
    failed = []
    for q, m in tests():
        key = [q.label, q.size, m, q.response]
        parts = []
        for k, (x, y, lab) in data.items():
            c = q.crust(k, m)
            g = c.prepare(x)(550.0).max(axis=-1)
            if g.min() < 0:
                for i, j in zip(*np.where(g < 0)):
                    failed.append(key + [k, *x[i, j], g[i, j]])
                break
            t, ph, z, b = evaluate(c, x, y, lab)
            for r, d, s, p, j in zip(lab, y, t, ph, range(len(x)), strict=True):
                raw.append(
                    key + list(r) + [*x[j, 0], d[0], s[0], p, z[j], s[1], s[2], b[j]]
                )
            u = lab[:, 3] == "upper"
            parts.append([lab[u], z[u], b[u]])
            for p in np.unique(lab[:, 0]):
                use = (lab[:, 0] == p) & u
                for cut in np.unique(lab[use, 2]):
                    v = use & (lab[:, 2] == cut)
                    vals.append(
                        key
                        + [
                            k,
                            p,
                            cut,
                            sum(v),
                            *metrics(z[v]),
                            metrics(b[v])[0],
                            b[v].max(),
                        ]
                    )
        if len(parts) < 3:
            continue
        lab, z, b = map(np.concatenate, zip(*parts, strict=True))
        for cut in CUTS:
            use = (lab[:, 1] != "LNC") | (lab[:, 2] == cut)
            k = np.where(use)[0][np.argmax(abs(z[use]))]
            by = [metrics(z[use & (lab[:, 1] == s)]) for s in data]
            grouped.append(
                key
                + [
                    cut,
                    sum(use),
                    *metrics(z[use]),
                    metrics(b[use])[0],
                    b[use].max(),
                    lab[k, 0],
                    z[k],
                    sum(abs(z[use]) > 20),
                    sum(abs(z[use]) > 50),
                    *[a[0] for a in by],
                    *[a[-1] for a in by],
                ]
            )
    key = "trial size method response "
    save("panel_failures", key + "sys a b c max_drive_550", failed)
    save(
        "panel_series", key + "sys panel cut n " + SCORE + " pixel_rms pixel_peak", vals
    )
    save(
        "panel_detail",
        key + "panel sys cut type a b c y pred phase err pred_lo pred_hi favorable",
        raw,
    )
    save(
        "panel_scores",
        key
        + "cut n "
        + SCORE
        + " pixel_rms pixel_peak worst signed gt20 gt50 rms_LNC rms_LKC rms_NKC max_LNC max_LKC max_NKC",
        grouped,
    )


if __name__ == "__main__":
    main()
