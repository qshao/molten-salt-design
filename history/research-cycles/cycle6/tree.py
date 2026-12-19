"""Discrete symbolic regression of triple contributions with frozen binary limits."""

from degrees import HERE
from modes import modes
from lab import (
    ORDER,
    indices,
    combinations,
    Model,
    Derivative,
    features,
    ps as ps,
    np,
    R,
    save,
    read,
    DATA,
    IDS,
    run as run,
)
from context42 import correction, OPS, upper
from folds import rank, cv, all_metrics
from dataclasses import dataclass
from multiprocessing import Pool

OUT = HERE / "results"
BASE = Model(keep=("radial", "block", "overlap"))
KEYS = [("".join(c), a) for a in ("F", "Cl") for c in combinations(ORDER, 3)]
NODES = ["none", "b5", "b7", "b4", "q21", "q20", "m10", "a21", "shell", "field"]
SPLITS = ["net", "strong", "elastic", "spread", "gap", "skew"]
node = correction.__globals__["node"]


def atom(x, k, s, a, t):
    if k == "shell":
        n = np.array([1, 1, 4])
        p = 30 * np.prod(x**n)
        v = n / x
        b = p / (1 + p)
        return Derivative(
            -np.log1p(p),
            -b * v,
            b * (np.diag(v / x) - (1 - b) * np.outer(v, v)),
            0.0,
            0.0,
        ) * (R * t)
    if k == "field":
        g, v, h = node(x, "b+")
        return Derivative(g, v, h, g, 0.0) * (modes(s, a)["aligned"] / 6)
    return Derivative(*node(x, k), 0.0, 0.0) * (R * t)


@dataclass(frozen=True)
class Tree:
    codes: tuple

    def state(self, s, a, x, t):
        if s != "".join(sorted(s, key=ORDER.index)):
            v = np.argsort([ORDER.index(i) for i in s])
            w = np.argsort(v)
            z = self.state("".join(s[i] for i in v), a, x[v], t)
            return Derivative(z.g, z.v[w], z.h[np.ix_(w, w)], z.enthalpy, z.cp)
        z = BASE.state(s, a, x, t)
        for ix, tri in indices(s):
            k = self.codes[KEYS.index((tri, a))]
            if k == "none":
                continue
            j = atom(x[ix], k, tri, a, t)
            z.g += j.g
            z.v[ix] += j.v
            z.h[np.ix_(ix, ix)] += j.h
            z.enthalpy += j.enthalpy
        return z

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


def library():
    rows = []
    models = {}
    cost = {}
    seen = {}

    def add(name, codes, n):
        codes = tuple(codes)
        key = seen.setdefault(codes, name)
        if key == name:
            models[name] = Tree(codes)
            cost[name] = n
        rows.append(
            dict(
                model=name,
                unique=key,
                entries=n,
                **{"-".join(x): y for x, y in zip(KEYS, codes)},
            )
        )

    for k in NODES:
        add(k, [k] * 20, 8 + (k != "none") + (k == "field"))
    for split in SPLITS:
        for pos in NODES:
            for neg in NODES:
                if pos == neg:
                    continue
                add(
                    f"{split}_{pos}_{neg}",
                    [pos if features(*q)[split] > 0 else neg for q in KEYS],
                    9
                    + int(pos != "none")
                    + int(neg != "none")
                    + int("field" in (pos, neg)),
                )
    for pos in NODES:
        for neg in NODES:
            add(
                f"edit_{pos}_{neg}",
                [
                    (pos if features(*q)["elastic"] > 0 else neg)
                    if OPS.get(q) == "b5"
                    else OPS.get(q, "none")
                    for q in KEYS
                ],
                11 + int(pos != neg) + int("field" in (pos, neg)),
            )
    return rows, models, cost


def compute(task):
    i, local = task
    q = DATA[i]
    full = ["none"] * 20
    for (ix, s), k in zip(indices(q.s), local):
        full[KEYS.index((s, q.a))] = k
    t, p = upper(Tree(tuple(full)), q.s, q.a, np.array(q.x))
    return i, local, t - q.t


def search():
    rows, models, cost = library()
    save(OUT / "library.csv", rows)
    source = HERE.parent / "cycle4/results/temperatures.csv"
    e0 = {
        int(q["id"]): float(q["error_K"])
        for q in read(source)
        if q["id"].isdigit() and q["model"] == "study38"
    }
    ids = [i for i in IDS if len(DATA[i].s) > 2]

    def local(i, m):
        q = DATA[i]
        return tuple(m.codes[KEYS.index((s, q.a))] for ix, s in indices(q.s))

    tasks = sorted({(i, local(i, m)) for m in models.values() for i in ids})
    with Pool(4) as pool:
        vals = pool.map(compute, tasks)
    save(
        OUT / "roots.csv",
        [dict(id=i, nodes=" ".join(k), error_K=r) for i, k, r in vals],
    )
    cache = {(i, k): r for i, k, r in vals}
    e = {
        n: {**e0, **{i: cache[i, local(i, m)] for i in ids}} for n, m in models.items()
    }
    assert max(abs(e["edit_b5_b5"][i] - e0[i]) for i in IDS) < 1e-6
    screen = [
        dict(entries=cost[n], **all_metrics(v, n, "full", e0)) for n, v in e.items()
    ]
    save(OUT / "screen.csv", screen)
    for label, admit in [
        ("compact", lambda n: cost[n] <= 10),
        ("split", lambda n: not n.startswith("edit_")),
        ("extended", lambda n: True),
    ]:
        folder = OUT / label
        folder.mkdir(exist_ok=True)
        pool = {k: v for k, v in e.items() if admit(k)}
        cv({"study38": e0, **pool}, folder, cost)
        names = sorted(pool)
        err = np.array([[pool[n][i] for i in IDS] for n in names])
        best = names[
            rank(err, np.ones(len(IDS), bool), np.array([cost[n] for n in names]))[
                "raw"
            ]
        ]
        print(label, len(pool), best)
        cv_without(pool, cost, folder, e0)


def cv_without(pool, cost, folder, e0):
    from folds import groups

    names = sorted(pool)
    err = np.array([[pool[n][i] for i in IDS] for n in names])
    rows = []
    summary = []
    for axis in ["system", "source", "provenance", "halide", "cation"]:
        mapping = groups(axis) if axis != "cation" else {}
        held = {}
        for key in sorted(set(mapping.values())) if mapping else ORDER:
            test = np.array(
                [mapping[i] == key if mapping else key in DATA[i].s for i in IDS]
            )
            k = names[rank(err, ~test, np.array([cost[n] for n in names]))["raw"]]
            part = {i: pool[k][i] for i, t in zip(IDS, test) if t}
            held.update(part)
            rows.append(dict(axis=axis, group=key, **all_metrics(part, k, "held", e0)))
        if mapping:
            summary.append(
                dict(axis=axis, **all_metrics(held, "no_fallback", "held", e0))
            )
    save(folder / "forced_folds.csv", rows)
    save(folder / "forced.csv", summary)


if __name__ == "__main__":
    search()
