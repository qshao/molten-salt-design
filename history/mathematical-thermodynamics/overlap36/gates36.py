"""Fixed decisions on ion pairs. No system identifiers enter the gate."""

from functools import lru_cache
from dataclasses import dataclass
from itertools import product
import multiprocessing as mp
import os
import numpy as np
from cage36 import Cage, Inputs, inputs, base, run
from orientation36 import center
from ladder35 import pure, R, save, ANIONS
from experiment36 import (
    COLUMNS,
    PRIMARY,
    CONTROL,
    compare,
    key,
    TAG,
    guard,
    DETAIL,
    residuals,
    scores,
    PAIRS,
)

LARGE = ("field", "elastic")
MEDIUM = ("elastic", "fusion")
POLICY = ("weak", "single", "full", "open", "omit", "hot", "ideal", "limited", "taper")
MECH = ("field", "strain", "joint")


@dataclass(frozen=True)
class Gate:
    name: str = "open"
    mech: str = "strain"
    degree: int = 0
    strain: str = "shared"
    field: str = "mutual"
    low: str = "elastic"
    high: str = "field"
    params: Inputs = Inputs()
    z: int = 6

    @property
    def key(self):
        return f"{self.strain}_{self.field}_d{self.degree}_{self.mech}_{self.low[0]}{self.high[0]}_{self.name}"

    @property
    def core(self):
        return Cage(
            self.degree,
            self.strain,
            self.field,
            "together",
            params=self.params,
            z=self.z,
        )

    def state(self, s, a, x, t):
        return run(s, a, x, t, self.core, extra=self.response(s, a, t))

    def __call__(self, s, a, x, t):
        return run(s, a, x, t, self.core, False, (self.response(s, a, t, False),))[0]

    def response(self, s, a, t, full=True):
        return center(t, *partition(s, a, self), full=full)


def meanpair(v):
    return 0.5 * (v[:, None] + v[None, :])


@lru_cache(4096)
def scales(s, a, core):
    d, k, p, A, fb = inputs(s, a, core.z, core.params)
    b = base(s, a, core)[3]
    tm, h, _ = pure(s, a)
    ideal = meanpair(1 / (1 / tm + R * np.log(2) / h))
    t = meanpair(tm)
    return A, b, p, t, ideal, meanpair(h)


@lru_cache(32768)
def partition(s, a, law):
    A, b, p, t, ideal, fusion = scales(s, a, law.core)
    z = law.z
    E = {"strain": A, "field": b, "joint": np.sqrt(A * b)}[law.mech]
    mid = {"elastic": A > 3 * R * t, "fusion": A > fusion}[law.low]
    high = {"field": p > R * t, "elastic": A > z * R * t}[law.high]
    n = np.where(mid, z, 1)
    logb = np.full(A.shape, np.log(2.0))
    name = law.name
    if name == "weak":
        n = np.ones_like(n)
    elif name == "single":
        n = np.where(high, 1, n)
    elif name == "full":
        logb = np.where(high, np.log(z), logb)
    elif name == "open":
        logb = np.where(high, np.log(z - 1), logb)
    elif name == "omit":
        E = np.where(high, 0.0, E)
    elif name in ("ideal", "hot"):
        temp = ideal if name == "ideal" else t
        logb = np.maximum(logb, E / (z * R * temp))
    elif name == "limited":
        E = np.minimum(E, z * R * t * np.log(2))
    elif name == "taper":
        # Soft saturation of log b toward ln(z) as P/RT rises.
        y = (p / (R * t)) ** z
        logb = logb + np.log(z / 2) * y / (1 + y)
    else:
        raise ValueError(name)
    return z / n, E * n / z, n * logb


def model_list():
    for m, d, g, f in product(
        MECH, [0, 2, 6], ["local", "shared", "axis"], ["bare", "mutual"]
    ):
        for label, low, h in product(POLICY, MEDIUM, LARGE):
            if label == "weak" and (low != MEDIUM[0] or h != LARGE[0]):
                continue
            if label in ("ideal", "hot", "limited", "taper") and h != LARGE[0]:
                continue
            yield Gate(label, m, d, g, f, low, h)


ALL = CONTROL + list(model_list())
LOOKUP = {m.key: m for m in ALL}
assert len(ALL) == len(LOOKUP)


def signature(law):
    if not isinstance(law, Gate):
        return law.key
    return law.core, tuple(
        v.tobytes() for a in ANIONS for v in partition("LNKC", a, law)
    )


def classes(laws=ALL):
    lookup = {}
    labs = []
    canonical = []
    for law in laws:
        label = signature(law)
        if label not in lookup:
            lookup[label] = len(canonical)
            canonical.append(law)
        labs.append(lookup[label])
    return canonical, np.array(labs)


def screen(law):
    e = residuals(law)
    g = guard(law)
    return e, g


def diagnostics(laws):
    rows = []
    for law in laws:
        if not isinstance(law, Gate):
            continue
        for a in ANIONS:
            for s in PAIRS:
                A, b, p, t, ideal, h = [z[0, 1] for z in scales(s, a, law.core)]
                m, g, offset = [z[0, 1] for z in partition(s, a, law)]
                n = law.z / m
                temp = g / (R * offset) if offset > 0 else np.inf
                p1 = 1 / (1 + np.exp(offset - g / (R * t)))
                rows.append(
                    [
                        law.key,
                        s,
                        a,
                        t,
                        ideal,
                        A,
                        b,
                        p,
                        h,
                        A / (3 * R * t),
                        A / h,
                        p / (R * t),
                        n,
                        np.exp(offset / n),
                        g,
                        temp,
                        p1,
                    ]
                )
    save(
        "gate_decisions",
        "law system anion t_m t_ideal A B P H_f A_thermal A_fus P_thermal n b gap half p_m",
        rows,
    )


def scopes(laws):
    subsets = {"gates": np.ones(len(laws), bool)}
    for name, rule in [
        (
            "minimal",
            lambda i: (
                i.name == "open"
                and i.low == "elastic"
                and i.high == "field"
                and i.mech == "strain"
            ),
        ),
        (
            "contrast",
            lambda i: (
                i.name in ["open", "full"] and i.low == "elastic" and i.high == "field"
            ),
        ),
        ("noncooperative", lambda i: i.name == "weak"),
        ("gradual", lambda i: i.name in ("ideal", "hot", "taper", "limited")),
        ("bounded", lambda i: i.name in ("open", "full", "ideal", "hot", "taper")),
        ("independent", lambda i: i.degree == 0),
        ("two", lambda i: i.degree == 2),
        ("six", lambda i: i.degree == 6),
        ("strain", lambda i: i.mech == "strain"),
        ("field", lambda i: i.mech == "field"),
        ("bare", lambda i: i.field == "bare"),
        ("symmetric", lambda i: i.strain == "local"),
        (
            "mechanistic",
            lambda i: (
                i.name == "open"
                and i.low == "elastic"
                and i.high == "field"
                and i.mech == "strain"
                and i.degree == 0
                and i.strain == "shared"
                and i.field == "mutual"
            ),
        ),
    ]:
        subsets[name] = np.array(
            [
                (not isinstance(i, Gate) and name != "mechanistic")
                or (isinstance(i, Gate) and rule(i))
                for i in laws
            ]
        )
    return subsets


def trial():
    chosen, labs = classes()
    print("labels", len(ALL), "distinct", len(chosen), flush=True)
    save(
        "equivalent",
        "name signature canonical",
        ([law.key, j, chosen[j].key] for law, j in zip(ALL, labs)),
    )
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        data = list(pool.imap(screen, chosen, chunksize=3))
    e = np.stack([a for a, b in data])
    g = [r for a, b in data for r in b]
    valid = np.array(
        [not any(row[-1] for row in b) and np.isfinite(a).all() for a, b in data]
    )
    print("eligible", valid.sum(), "out of", len(valid), flush=True)
    save("gate_guards", "law system anion n curvature entropy capacity fail", g)
    rec = []
    score = []
    for j, (law, er) in enumerate(zip(chosen, e)):
        score.extend(scores(er, [j, key(law), int(valid[j])]))
        rec.append([key(law), *er])
    save("gate_scores", "id_law law eligible " + COLUMNS, score)
    save("gate_errors", "law " + " ".join("e" + str(i) for i in range(len(TAG))), rec)
    subs = scopes(ALL)
    for k, v in list(subs.items()):
        if not (valid[labs] & v).any():
            del subs[k]
    folds, sm = compare({}, ALL, e[labs], valid[labs], subs, PRIMARY)
    save(
        "gate_folds",
        "plan scope split block id_law law max_ratio mean_ratio eligible_labels",
        folds,
    )
    save("gate_transfer", "plan scope split block " + COLUMNS, sm)
    full = {
        q[5] for q in folds if q[2] == "full" and q[0] in ("curves", "anchor", "all")
    }
    details = []
    for law in ALL:
        if key(law) in full:
            residuals(law, details)
    save("gate_points", DETAIL, details)
    diagnostics([q for q in ALL if key(q) in full])
    print([q[5] for q in folds if q[1] == "gates" and q[2] == "full"])


if __name__ == "__main__":
    trial()
