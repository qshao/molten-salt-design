"""Strict <10 K goal, conflicts and optimistic ceilings, kept separate from uncertainty."""

from itertools import combinations
import numpy as np
from ladder35 import read, save, ANIONS
from audit36 import MASKS, DATA, TAG, KEY, WIDTH, ALL, score, HEADER
from selection36 import OBS
from multi36 import MASS
from rubidium36 import boundary
from compatible36 import phase
from solids36 import raw

BINARY = np.isin(TAG, ["anchor", "curve"])
VALID = np.isin(
    TAG,
    [
        "anchor",
        "curve",
        "triple",
        "rb_other",
        "quad",
        "INL",
        "both",
        "S5",
        "kang_heat",
        "kang_cool",
    ],
)
EXTRA = VALID | np.isin(TAG, ["alternative", "axis_check", "printed"])
SETS = {
    k: MASKS[k]
    for k in "anchor curve curve_F curve_Cl curve_Li triple rb_other quad INL transfer section_S5 section_printed kang_heat kang_cool alternative axis_check thesis_clear thesis Dixon_heat".split()
}
SETS.update(
    binary=BINARY,
    primary=np.isin(TAG, ["anchor", "triple", "quad"]),
    width=VALID & np.isfinite(WIDTH),
    combined=VALID,
    all_variants=EXTRA,
)


def stats(e, m):
    ok = np.isfinite(e) & (abs(e) < 10)
    outside = abs(e) - np.where(np.isfinite(WIDTH), WIDTH, 0.0)
    return [
        *score(e, m),
        ok[m].sum(),
        np.sum(m & ~ok),
        np.sum((outside[m] < 10) & np.isfinite(outside[m])),
        int(ok[m].all()),
        np.sum(m & (abs(e) >= 20)),
        np.sum(m & (abs(e) >= 40)),
    ]


COLUMNS = HEADER + " under10 failed10 after_width all_under10 over20 over40"


def compare(laws):
    rows = []
    systems = []
    fail = []
    win = []
    for name, e in laws.items():
        for tag, mask in SETS.items():
            rows.append([name, tag, *stats(e, mask)])
        for k in np.unique(KEY[VALID]):
            for group, mask in [
                ("binary", BINARY),
                ("combined", VALID),
                ("all_variants", EXTRA),
            ]:
                m = mask & (KEY == k)
                if m.any():
                    systems.append([name, group, k, *stats(e, m)])
        for j in np.where(EXTRA)[0]:
            q = DATA[j]
            row = [
                name,
                j,
                int(VALID[j]),
                q.s,
                q.a,
                q.tag,
                q.source,
                "/".join(map(str, q.x)),
                q.t,
                q.width,
                q.t + e[j],
                e[j],
                max(abs(e[j]) - 10, 0),
                max(abs(e[j]) - q.width, 0),
            ]
            if not abs(e[j]) < 10:
                fail.append(row)
            else:
                win.append(row)
    save("ten_scores", "law group " + COLUMNS, rows)
    save("ten_systems", "law group key " + COLUMNS, systems)
    cols = "law id default s a tag source x T width calc error excess distance"
    save("ten_misses", cols, fail)
    save("ten_hits", cols, win)


def limits():
    # Equal nominal compositions, required local slope on distinct ones, and
    # three-point test in intervals containing no possible solid of that x.
    identical = []
    near = []
    seq = []
    for k in np.unique(KEY[BINARY]):
        ids = sorted(np.where(EXTRA & (KEY == k))[0], key=lambda i: DATA[i].x[0])
        for i, j in combinations(ids, 2):
            p, q = DATA[i], DATA[j]
            dx = q.x[0] - p.x[0]
            diff = abs(q.t - p.t)
            width = p.width + q.width
            row = [
                k,
                i,
                j,
                int(VALID[i] and VALID[j]),
                p.source,
                q.source,
                p.x[0],
                q.x[0],
                p.t,
                q.t,
                dx,
                diff,
            ]
            if dx < 1.0e-10:
                identical.append([*row, diff / 2, max((diff - width) / 2, 0)])
            elif dx < 0.025 and diff > 20:
                near.append([*row, (diff - 20) / dx, (diff - width - 20) / dx])
        s, a = DATA[ids[0]].s, DATA[ids[0]].a
        excluded = [(0.0, 0.0), (1.0, 1.0)]
        if s in ("KR", "RC") or (a == "Cl" and s in ("LN", "NK", "KC")):
            continue
        if s in ("LC", "LR"):
            mid = 1 / 3 if k == "LCCl" else 0.5
            excluded.append((mid, mid))
        if k in ("LNF", "NKF", "KCF"):
            excluded.append((0.0, {"LNF": 0.085, "NKF": 0.05, "KCF": 0.25}[k]))
        if k == "NRCl":
            excluded.extend([(0.0, 0.07), (0.98, 1.0)])
        for i, j, r in combinations(ids, 3):
            p, q, v = DATA[i], DATA[j], DATA[r]
            x, z, y = p.x[0], q.x[0], v.x[0]
            if not x < z < y or any(lo <= y and hi >= x for lo, hi in excluded):
                continue
            gap = q.t - max(p.t, v.t)
            if gap > 0:
                seq.append(
                    [
                        k,
                        i,
                        j,
                        r,
                        int(VALID[i] and VALID[j] and VALID[r]),
                        x,
                        z,
                        y,
                        p.t,
                        q.t,
                        v.t,
                        gap / 2,
                    ]
                )
    head = "key i j default source1 source2 x1 x2 T1 T2 dx gap "
    save("ten_identical", head + "min_peak min_distance", identical)
    save("ten_near", head + "slope slope_after_width", near)
    save("ten_turn", "key left center right default x1 x2 x3 T1 T2 T3 floor", seq)


def mass():
    obs = next(q for q in read("lipkina", "inputs") if q["point"] == "11")
    y = next(
        float(q["T"])
        for q in read("dixon", "inputs")
        if q["table"] == "S3" and q["event"] == "liquidus" and q["Cs"] == "0.750"
    )
    h = float(obs["T"])
    w = float(obs["u"]) + 3
    x0 = float(obs["xCs"])
    u = MASS[[0, -1]]
    nom = np.array([1 - x0, x0])

    def composition(m):
        n = m / u
        return n / n.sum()

    x = composition(np.array([float(obs["Li_mg"]), float(obs["Cs_mg"])]))
    rows = []
    for case, size, dev in [
        ("same", 100.0, 0.0),
        ("weighed", 100.0, 0.0),
        ("small_plus", 100.0, 0.1),
        ("small_minus", 100.0, -0.1),
        ("large_plus", 150.0, 0.1),
        ("large_minus", 150.0, -0.1),
    ]:
        a = nom if case == "same" else x
        b = composition(size * nom * u / (nom @ u) + np.array([dev, -dev]))
        dx = abs(a[0] - b[0])
        if dx < 1e-12:
            dx = 0.0
        for name, law in ALL.items():

            def f(q):
                return (
                    boundary("LC", "F", q, law)
                    if isinstance(law, str)
                    else phase(law, "LC", "F", q)
                )[0]

            left, right = f(a), f(b)
            projected = left - right
            rows.append(
                [
                    name,
                    case,
                    a[0],
                    b[0],
                    dx,
                    h,
                    y,
                    w,
                    (h - y - 20) / dx if dx else np.inf,
                    (h - y - 20 - w) / dx if dx else np.inf,
                    left,
                    right,
                    projected,
                    abs(h - y - projected) / 2,
                    max(0, (abs(h - y - projected) - w) / 2),
                ]
            )
    save(
        "ten_mass",
        "law scenario xThesis xDixon dx Tth Td widths required after_width calc_th calc_d gap min_shift_peak min_shift_distance",
        rows,
    )


def oracle():
    names = {q["law"] for q in read("selection_guards") if float(q["curvature"]) > 0}
    table = [q for q in read("selection_matrix") if q["law"] in names]
    keys = [q["law"] for q in table]
    e = np.full((len(keys), len(DATA)), np.nan)
    e[:, OBS] = np.array([[float(row["r" + str(i)]) for i in OBS] for row in table])
    records = []
    scores = []
    for tag, m in [
        ("binary", BINARY),
        ("anchor", TAG == "anchor"),
        ("curve", TAG == "curve"),
    ]:
        for unit in ("common", "pair", "salt", "point"):
            ids = np.where(m)[0]
            groups = {
                "common": np.full(len(ids), "all"),
                "pair": np.array([DATA[i].s for i in ids]),
                "salt": KEY[m],
                "point": ids,
            }[unit]
            for rule in ("peak", "count"):
                z = np.full(len(DATA), np.nan)
                for k in np.unique(groups):
                    sel = ids[groups == k]
                    errors = abs(e[:, sel])
                    worst = np.max(errors, axis=1)
                    failed = (~(errors < 10.0)).sum(1)
                    best = np.lexsort(
                        (failed, worst) if rule == "peak" else (worst, failed)
                    )[0]
                    z[sel] = e[best, sel]
                    records.append(
                        [
                            tag,
                            unit,
                            rule,
                            k,
                            keys[best],
                            len(sel),
                            failed[best],
                            worst[best],
                        ]
                    )
                scores.append([tag, unit, rule, len(keys), *stats(z, m)])
    save("ten_oracle", "group per rank subset chosen n failed peak", records)
    save("ten_oracle_scores", "group per rank choices " + COLUMNS, scores)


def pure():
    from rubidium36 import fusion, reference
    from ladder35 import pure as standard
    from scipy.optimize import brentq

    rows = []
    for s in "LNKRC":
        for a in ANIONS:
            ref = reference(a)[0] if s == "R" else standard(s, a)[0].item()
            tm = brentq(
                lambda t: fusion(a, t) if s == "R" else raw(s, a, t).item(),
                700.0,
                1400.0,
            )
            rows.append([s, a, ref, tm, tm - ref, int(abs(tm - ref) < 10)])
    save("ten_pure", "s a reference T error under10", rows)


def main():
    points = read("audit_points")
    laws = {
        name: np.array([float(p["error"]) for p in points if p["law"] == name])
        for name in ALL
    }
    compare(laws)
    limits()
    mass()
    oracle()
    pure()


if __name__ == "__main__":
    main()
