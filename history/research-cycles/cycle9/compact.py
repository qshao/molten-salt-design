from search import (
    DATA,
    IDS,
    MOTIFS,
    OUT,
    Pool,
    Rule,
    all_metrics,
    dataclass,
    energy,
    errors,
    features,
    indices,
    np,
    save,
    selection,
    tr,
    upper,
)
from lab import CORE


@dataclass(frozen=True)
class SmallRule(Rule):
    def calc(self, s, a, x, t):
        z = CORE.state(s, a, x, t)
        for ix, tri in indices(s):
            k = self.parts[tr.KEYS.index((tri, a))]
            if k == "none":
                continue
            f = energy(k, x[ix], t)
            z.g += f.g
            z.v[ix] += f.v
            z.h[np.ix_(ix, ix)] += f.h
        return z


def small_library():
    models = {}
    cost = {}
    table = []
    seen = {}
    for term0 in ["join", "apart", "both", "free"] + MOTIFS[3:]:
        for feature in ["all", *tr.SPLITS]:
            for sign in [True] if feature == "all" else [True, False]:
                name = term0 + "_" + feature + ("_pos" if sign else "_neg")
                m = SmallRule(
                    tuple(
                        term0
                        if feature == "all" or bool(features(*q)[feature] > 0) == sign
                        else "none"
                        for q in tr.KEYS
                    )
                )
                key = seen.setdefault(m, name)
                models[key] = m
                cost[key] = min(cost.get(key, 10), 9 + (feature != "all"))
                table.append(
                    dict(
                        model=name,
                        unique=key,
                        entries=cost[key],
                        **{"-".join(q): k for q, k in zip(tr.KEYS, m.parts)},
                    )
                )
    return models, cost, table


def point(task):
    i, p = task
    q = DATA[i]
    codes = ["none"] * 20
    for k, (_, tri) in zip(p, indices(q.s)):
        codes[tr.KEYS.index((tri, q.a))] = k
    t, phase = upper(SmallRule(tuple(codes)), q.s, q.a, np.array(q.x))
    return task, t - q.t


def solve_compact():
    folder = OUT / "core"
    folder.mkdir(exist_ok=True)
    ms, cost, rows = small_library()
    save(folder / "library.csv", rows)
    base = errors(OUT)["study38"]

    def local(i, m):
        return m.local(DATA[i].s, DATA[i].a)[0]

    ids = [i for i in IDS if len(DATA[i].s) > 2]
    tasks = sorted({(i, local(i, m)) for m in ms.values() for i in ids})
    with Pool(3) as pool:
        roots = dict(pool.map(point, tasks))
    save(
        folder / "roots.csv",
        [dict(id=i, terms=" ".join(p), error_K=v) for (i, p), v in roots.items()],
    )
    E = {"study38": base}
    for name, m in ms.items():
        E[name] = {**base, **{i: roots[i, local(i, m)] for i in ids}}
    cost["study38"] = 10
    save(
        folder / "screen.csv",
        [dict(entries=cost[n], **all_metrics(E[n], n, "full", base)) for n in ms],
    )
    selection(E, cost, folder)


if __name__ == "__main__":
    solve_compact()
