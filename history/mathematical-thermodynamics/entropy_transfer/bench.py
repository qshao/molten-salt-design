"""Disaggregated tests, including consistency across versions and phase sensitivity."""

import numpy as np
from base28 import SCORE, save, metrics
from binary import inherited, liquidus, contact, direct_contact
import heavy_transfer as ht
from evidence import dixon, upper, XMASS, CSDATA


def cases(j):
    _, x, t, _ = ht.points(j)
    yield "old", x, t, np.full(x.shape, np.nan)
    if j == 3:
        yield "OR104", np.array([0.43]), np.array([748.15]), np.array([np.nan])
    else:
        t = np.array([float(r["T"]) for r in CSDATA])
        x = 1 - np.array([float(r["xCs"]) for r in CSDATA])
        yield "thesis", x, t, np.full_like(x, 2.5)
        yield "mass", XMASS, t, np.full_like(x, 2.5)
        m = upper("L4")
        yield "L4", 1 - m[:, 0], m[:, 1], np.full(len(m), np.nan)
        yield "L4_lessCs", 1 - m[:, 2], m[:, 1], np.full(len(m), np.nan)
        yield "L4_moreCs", 1 - m[:, 3], m[:, 1], np.full(len(m), np.nan)
        d = dixon(3)
        yield (
            "S3",
            np.array([float(r["Li"]) for r in d]),
            np.array([float(r["T"]) for r in d]),
            np.full(len(d), 3.0),
        )


def calc(edge, detail=True):
    samples = list(cases(edge.j))
    ix = np.cumsum([0] + [len(v[1]) for v in samples])
    x = np.concatenate([v[1] for v in samples])
    pred, solid, h, k, s = liquidus(edge, x)
    rows = []
    scores = []
    for (name, z, t, w), a, b in zip(samples, ix[:-1], ix[1:], strict=True):
        if name.startswith("L4_"):
            continue
        group = slice(a, b)
        e = pred[group] - t
        p = np.argmax(abs(e))
        da = np.full_like(e, np.nan)
        if name == "L4":
            u = upper("L4")
            n = len(u)
            # min/max attainable distance using the endpoints for monotone branches
            v = np.stack([pred[a:b], pred[a + n : b + n], pred[a + 2 * n : b + 2 * n]])
            # If the phase changes the center and endpoints are a sensitivity sample only.
            da = np.maximum.reduce(
                [v.min(axis=0) - u[:, 5], u[:, 4] - v.max(axis=0), np.zeros_like(e)]
            )
        scores.append(
            [
                name,
                len(z),
                *metrics(e),
                z[p],
                e[p],
                np.sum(abs(e) > 15),
                np.sum(solid[group] == 2),
                np.max(da),
                np.max(abs(e / w)),
            ]
        )
        if detail:
            for i, r in enumerate(e):
                m = a + i
                rows.append(
                    [
                        name,
                        i + 1,
                        x[m],
                        t[i],
                        w[i],
                        pred[m],
                        r,
                        r / w[i],
                        solid[m],
                        h[m],
                        k[m],
                        s[m],
                        da[i],
                    ]
                )
    return scores, rows


SCORE_FIELDS = (
    "sample n "
    + SCORE
    + " worst_xLi signed_worst over15 n_compound read_peak_sample peak_width"
)
DETAIL_FIELDS = "sample number xLi T width pred residual scaled solid latent curvature slope read_abs_sample"


def topology(edge):
    rows = []
    for i in (0, 1):
        x, t, kind, v, h, c, k = contact(edge, i)
        slope = t * ((1 - i) - x) * k / h
        central = t * (0.5 - x) * k / c
        rows.append([i, x, t, kind, v, h, c, k, slope, central])
    return rows


JUNCTION_FIELDS = "side xLi T kind remaining_G L_terminal L_compound curvature terminal_slope middle_slope"


def variants(j):
    for law, ent in [
        ("old", "base"),
        ("coherent", "base"),
        ("trace", "supply_local"),
        ("coherent", "supply_local"),
    ]:
        pairs = [("SP", "carry"), ("SP", "fixed"), ("SP", "A4")]
        if j == 4:
            pairs.extend(
                [
                    ("D", "carry"),
                    ("D", "fixed"),
                    ("D", "parallel"),
                    ("SP", "D"),
                    ("SP", "D_parallel"),
                    ("D", "D"),
                    ("D", "a"),
                    ("D", "b"),
                    ("D", "NK"),
                    ("D", "D_match"),
                    ("Capelli2018", "carry"),
                    ("Sprouster2022", "carry"),
                ]
            )
        for ref, m in pairs:
            yield inherited(j, law, ent, ref, m)


def main():
    out, detail, junction, unshifted = [], [], [], []
    for j in (3, 4):
        for e in variants(j):
            prefix = [j, e.label, e.ref, e.middle]
            a, b = calc(e)
            out.extend([prefix + r for r in a])
            detail.extend([prefix + r for r in b])
            junction.extend([prefix + r for r in topology(e)])
            unshifted.append(prefix + list(direct_contact(e)))
    keys = "j liquid pure solid "
    save("bench", keys + SCORE_FIELDS, out)
    save("bench_points", keys + DETAIL_FIELDS.replace(" solid ", " phase "), detail)
    save("bench_contacts", keys + JUNCTION_FIELDS, junction)
    save("bypass", keys + "xLi T D_compound", unshifted)


if __name__ == "__main__":
    main()
