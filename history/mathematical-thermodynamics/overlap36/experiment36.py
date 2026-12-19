"""Shared evaluation and group scoring for exploratory mechanisms."""

from functools import lru_cache
from itertools import product, combinations
from dataclasses import dataclass
import numpy as np
from ladder35 import CODE, ANIONS, PHASES, composition, read, save
from curves36 import marker_data
from cage36 import Cage, run, PAIRS
from liquid36 import Law, evaluate
from solids36 import IDEAL, SP, point, sp_terms
from validation36 import cpbase, weighted_slope
from search36 import HEAT

CONTROL = [Law(IDEAL), Law(), Law(("direct", "screen"), 2)]
CAGES = [
    Cage(d, r, f, st, m)
    for d, r, f, st, m in product(
        [12, 6, 0],
        ["local", "axis", "global", "shared", "half"],
        ["bare", "mutual"],
        ["outside", "together"],
        [0, 1, 3],
    )
    if d or st == "outside"
]
ISOLATE = [Cage(0, "none"), Cage(0, "local", "none"), Cage(0, "global", "none")]
UNIVERSE = CONTROL + CAGES + ISOLATE
LABELS = {law.key: law for law in UNIVERSE}


@dataclass(frozen=True)
class Sample:
    s: str
    a: str
    tag: str
    source: str
    x: tuple
    t: float
    target: float
    width: float = float("nan")

    @property
    def id(self):
        return self.s + self.a


def observations():
    for i, q in enumerate(PHASES):
        group = (
            "anchor"
            if i < 12
            else "triple"
            if i < 19
            else "quad"
            if i < 20
            else "alternative"
        )
        t = float(q["T_K"])
        yield Sample(
            q["system"],
            q["anion"],
            group,
            q["source"],
            tuple(composition(q)),
            t,
            t,
            float(q["width"] or "nan"),
        )
    for s, a, g, x, t in marker_data():
        width = 2.5 if g == "thesis" else np.nan
        yield Sample(s, a, "curve", g, (x, 1 - x), t, t, width)
    for q in read("observations", "inputs"):
        x, t, y, w = map(float, (q["x"], q["T"], q["H"], q["width"]))
        yield Sample("LK", "F", "heatF", q["source"], (x, 1 - x), t, y, w)
    for x, t, y, w in HEAT["Cl"]:
        yield Sample("LK", "Cl", "heatCl", "drop", tuple(x), t, y, w)
    for (s, a), q in SP.items():
        if q["role"] not in ("cal", "repeat"):
            continue
        t = float(q["T_cal"])
        for u in np.arange(1, 20) * 0.05:
            x = np.array([u, 1 - u])
            yield Sample(s, a, q["role"], q["eq"], tuple(x), t, sp_terms(s, a, x, t)[2])
    for q in read("printed_slopes", "inputs"):
        if q["j"] == "3" or float(q["xLi"]) == 0:
            continue
        s = "LK" if q["j"] == "2" else "LC"
        u, y, w = map(float, (q["xLi"], q["Cp"], q["scale"]))
        yield Sample(s, "F", "slope", q["j"], (u, 1 - u), 0.0, y, w)


SAMPLES = list(observations())
TAG = np.array([q.tag for q in SAMPLES])
SOURCE = np.array([q.source for q in SAMPLES])
SYSTEM = np.array([q.s for q in SAMPLES])
HALIDE = np.array([q.a for q in SAMPLES])
GROUP = np.array([q.id for q in SAMPLES])
WIDTH = np.array([q.width for q in SAMPLES])
TARGET = np.array([q.target for q in SAMPLES])
BIN = np.array([len(q.s) == 2 for q in SAMPLES])
TAGS = list(dict.fromkeys(TAG))
PANEL = "anchor", "curve", "heatF", "heatCl", "cal", "slope"
IDS = np.array([s + a for a in ANIONS for s in PAIRS])
COLOR = list(zip(HALIDE, SYSTEM))


@lru_cache(None)
def time_data(j, u):
    return np.array(
        [
            [float(r[k]) for k in ("T", "sd")]
            for r in read("beilmann", "inputs")
            if r["j"] == j and float(r["xLi"]) == u
        ]
    ).T


def state(s, a, x, t, law):
    if isinstance(law, Law):
        return evaluate(s, a, x, t, law)
    if hasattr(law, "state"):
        return law.state(s, a, x, t)
    return run(s, a, x, t, law)


def measure(q, law, kind="table", mode="mixed"):
    s, a, x = q.s, q.a, np.array(q.x)
    if q.tag in ("heatF", "heatCl", "cal", "repeat"):
        return (
            (sp_terms(s, a, x, q.t)[2] if law == "SP" else state(s, a, x, q.t, law)[2]),
            "",
            None,
        )
    if q.tag == "slope":
        t, sd = time_data(q.source, q.x[0])
        hm = np.array([state(s, a, x, T, law)[2] for T in t]) if law != "SP" else 0.0
        return weighted_slope(t, t * (x @ cpbase(s, a)) + hm, 1 / sd**2), "", None
    if law == "SP" and len(s) > 2:
        return np.nan, "", None
    return point(s, a, x, law, kind, mode)


def residuals(law, details=None):
    out = []
    for i, q in enumerate(SAMPLES):
        p, solid, y = measure(q, law)
        out.append(p - q.target)
        if details is not None:
            details.append(
                [
                    key(law),
                    i,
                    q.s,
                    q.a,
                    q.tag,
                    q.source,
                    q.x[0],
                    q.t,
                    q.target,
                    q.width,
                    p,
                    p - q.target,
                    solid,
                    y,
                ]
            )
    return np.array(out)


def key(law):
    return law if isinstance(law, str) else law.key


def guard(law, order=6, temps=(500, 700, 950, 1250, 1500)):
    failures = []
    for k in range(2, 5):
        for ids in combinations(CODE, k):
            s = "".join(ids)
            for a in ANIONS:
                C = cpbase(s, a)
                w = np.full(3, np.inf)
                n = 0
                for steps in combinations(range(1, order), k - 1):
                    x = np.diff([0, *steps, order]) / order
                    for t in temps:
                        r = state(s, a, x, t, law)
                        w = np.minimum(w, [r[7], r[6], r[3] + C @ x])
                        n += 1
                failure = not np.all(w > 0)
                failures.append([key(law), s, a, n, *w, int(failure)])
    return failures


def system_weight(mask):
    """Equal weight per chemistry present, then equal weight for points."""
    mu, lab, n = np.unique(GROUP[mask], return_inverse=True, return_counts=True)
    return 1.0 / (n[lab] * len(mu))


def summarize(e, mask, weight="group"):
    if e.ndim == 1:
        e = e[None, :]
    xx = e[:, mask]
    w = (
        system_weight(mask)
        if weight == "group"
        else np.full(mask.sum(), 1.0 / mask.sum())
    )
    return np.sqrt(xx**2 @ w), np.max(np.abs(xx), axis=1)


PREFERENCE = dict(zip(PANEL, [20.0, 20.0, 500.0, 200.0, 500.0, 8.0]))


def risk(e, train, panels, weight="group", scale="ideal"):
    # Normalize scores using training data only.
    blocks = []
    for tag in panels:
        mask = (TAG == tag) & train
        if not mask.any():
            continue
        if scale == "tail":
            for g in np.unique(GROUP[mask]):
                rms, peak = summarize(e, mask & (GROUP == g))
                blocks.extend([rms / PREFERENCE[tag], peak / (2 * PREFERENCE[tag])])
            continue
        v = e
        if scale == "width" and tag in ("heatF", "heatCl", "slope"):
            v = e / np.where(np.isfinite(WIDTH), WIDTH, 1.0)
        blocks.extend(summarize(v, mask, weight))
    a = np.column_stack(blocks)
    ratios = a if scale == "tail" else a / a[0]
    ratios[~np.isfinite(ratios)] = np.inf
    return ratios.max(1), ratios.mean(1)


def select(e, train, panels, valid, weight="group", scale="ideal", pre=None):
    worst, avg = risk(e, train, panels, weight, scale) if pre is None else pre
    ids = np.where(valid)[0]
    return min(ids, key=lambda j: (worst[j], avg[j], j)), worst, avg


def splits():
    yield "full", "all", BIN.copy()
    for s in PAIRS:
        yield "pair", s, SYSTEM == s
    for a in ANIONS:
        yield "anion", a, HALIDE == a
    for c in CODE:
        yield "cation", c, np.array([c in q for q in SYSTEM]) & BIN


def scores(e, case, mask=None):
    if mask is None:
        mask = np.ones(len(TAG), bool)
    for tag in TAGS:
        active = mask & (TAG == tag)
        if not active.any():
            continue
        rms, peak = summarize(e, active)
        i = np.where(active)[0][np.argmax(abs(e[active]))]
        known = active & np.isfinite(WIDTH)
        num = known.sum()
        z = e[known] / WIDTH[known]
        yield [
            *case,
            tag,
            active.sum(),
            rms[0],
            peak[0],
            GROUP[i],
            i,
            e[i],
            num,
            (abs(z) <= 1.0).sum(),
            np.sqrt((z * z).mean()) if num else None,
            abs(z).max() if num else None,
        ]


COLUMNS = "tag n rms peak worst_group id worst_error widths inside z_rms z_peak"
DETAIL = "law id system anion tag source first T target width predicted error solid y"


def compare(dd, laws, e, valid, scopes, plans):
    folds = []
    summary = []
    for plan, terms, weight, scale, allowed in plans:
        for split, block, mask in splits():
            fit = ~mask & allowed if split != "full" else allowed
            pre = risk(e, fit, terms, weight, scale)
            for scope, reg in scopes.items():
                j, w, a = select(e, fit, terms, valid & reg, weight, scale, pre)
                chosen = key(laws[j])
                folds.append(
                    [
                        plan,
                        scope,
                        split,
                        block,
                        j,
                        chosen,
                        w[j],
                        a[j],
                        np.count_nonzero(valid & reg),
                    ]
                )
                dd[plan, scope, split, block] = (e[j], chosen, mask)
        for scope in scopes:
            for split in ["full", "pair", "anion", "cation"]:
                v = np.full(len(TAG), np.nan)
                for sp, bl, mask in splits():
                    if sp == split:
                        err = dd[plan, scope, split, bl][0]
                        v[mask] = err[mask]
                        if sp == "full":
                            v = err
                        if sp == "cation":
                            summary.extend(scores(err, [plan, scope, split, bl], mask))
                if split != "cation":
                    summary.extend(
                        scores(
                            v,
                            [plan, scope, split, "all"],
                            None if split == "full" else BIN,
                        )
                    )
                else:
                    # Each system appears exactly twice. Report the largest absolute
                    # residual from the two different omission tests at each point.
                    choices = [
                        np.where(m, dd[plan, scope, sp, bl][0], 0.0)
                        for sp, bl, m in splits()
                        if sp == "cation"
                    ]
                    w = np.stack(choices)
                    high = w[np.argmax(abs(w), axis=0), np.arange(w.shape[1])]
                    summary.extend(
                        scores(high, [plan, scope, "both_cations", "larger"], BIN)
                    )
    return folds, summary


PRIMARY = [
    ("anchor", ("anchor", "heatF", "heatCl"), "group", "ideal", BIN),
    ("curves", PANEL[:4], "group", "ideal", BIN),
    ("weighted", PANEL[:4], "group", "width", BIN),
    ("point", PANEL[:4], "point", "ideal", BIN),
    ("all", PANEL, "group", "ideal", BIN),
    ("phase", PANEL[:2], "group", "ideal", BIN),
    (
        "journal",
        PANEL[:4],
        "group",
        "ideal",
        BIN & ~np.isin(SOURCE, ["thesis", "S3", "upper"]),
    ),
    (
        "historical",
        PANEL[:4],
        "group",
        "ideal",
        BIN & ~np.isin(SOURCE, ["thesis", "S3", "L4", "upper", "square"]),
    ),
]


def check(law):
    return residuals(law), guard(law)


def trial():
    import multiprocessing as mp
    import os

    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        collection = pool.map(check, UNIVERSE, chunksize=2)
    e = np.stack([a for a, b in collection])
    g = [r for a, b in collection for r in b]
    valid = np.array(
        [not any(row[-1] for row in b) and np.isfinite(a).all() for a, b in collection]
    )
    print("eligible", valid.sum(), "out of", len(valid))
    save("cage_guards", "law system anion n curvature entropy capacity fail", g)
    rec = []
    score = []
    for j, (law, er) in enumerate(zip(UNIVERSE, e)):
        score.extend(scores(er, [j, key(law), int(valid[j])]))
        rec.append([key(law), *er])
    save("cage_scores", "id_law law eligible " + COLUMNS, score)
    save("cage_errors", "law " + " ".join("e" + str(i) for i in range(len(TAG))), rec)
    details = []
    control = residuals("SP", details)
    save("assessment", DETAIL, details)
    save("assessment_scores", COLUMNS, scores(control, [], BIN))
    scope = {
        "fixed35": np.array([law == CONTROL[1] for law in UNIVERSE]),
        "restricted": np.array(
            [
                law in (CONTROL[0], CONTROL[2])
                or (law in CAGES and law.modes == 0 and law.field == "bare")
                for law in UNIVERSE
            ]
        ),
        "symmetric": np.array(
            [
                law in CONTROL or (law in CAGES and law.strain == "local")
                for law in UNIVERSE
            ]
        ),
        "coherent": np.array(
            [
                law in CONTROL or (law in CAGES and law.strain == "global")
                for law in UNIVERSE
            ]
        ),
        "cage": np.array([law in CONTROL + CAGES for law in UNIVERSE]),
        "unfiltered": np.ones(len(UNIVERSE), bool),
    }
    folds, sm = compare({}, UNIVERSE, e, valid, scope, PRIMARY)
    save(
        "cage_folds",
        "plan scope split block id_law law max_ratio mean_ratio eligible",
        folds,
    )
    save("cage_transfer", "plan scope split block " + COLUMNS, sm)
    full = {
        q[5] for q in folds if q[2] == "full" and q[0] in ("curves", "anchor", "all")
    }
    details = []
    for law in UNIVERSE:
        if key(law) in full or law in CONTROL or law == Cage():
            residuals(law, details)
    save("cage_points", DETAIL, details)
    print([q[5] for q in folds if q[1] == "cage" and q[2] == "full"])


if __name__ == "__main__":
    trial()
