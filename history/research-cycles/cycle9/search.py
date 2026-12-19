"""Mechanism selection on fixed thermodynamic functions."""

from pathlib import Path
import sys

D9 = Path(__file__).resolve().parent
sys.path.insert(0, str(D9.parent / "cycle8"))
from edges import shell
from dataclasses import dataclass
from curvature import Curve
from common import (
    Canonical,
    DATA,
    Derivative,
    IDS,
    Model,
    ORDER,
    Pool,
    R,
    all_metrics,
    brentq,
    cv,
    errors,
    evaluate,
    extra,
    groups,
    lru_cache,
    np,
    ps,
    read,
    save,
    shapes,
    tangent,
    test,
    tr,
)
from lab import features, indices
from context42 import OPS, upper
from collections import Counter

OUT = D9 / "results"
MOTIFS = ["none", "b5", "b4"] + [f"{k}{j}" for k in ["log", "avg"] for j in range(6)]
SMALL = ["b5", "b4", "none", "join", "apart", "both", "free", "half"]
BINS = ["old", "lc", "nk", "both"]
BINKEY = {"lc": ("LC", "Cl"), "nk": ("NK", "F")}


def keys(b):
    return tuple(pair for name, pair in BINKEY.items() if b in (name, "both"))


def applies(key, s, a):
    return key[1] == a and all(k in s for k in key[0])


def energy(tag, x, t):
    if tag in ["b5", "b4", "none"]:
        return tr.atom(x, tag, "LNK", "F", t)
    if tag in SMALL:
        half = tag == "half"
        outside = 1 - x.sum()
        arg = tuple(x) if outside < 1e-14 else (*x, outside)
        # Use only the motif of the first three active ions.
        if len(arg) == 4:
            z = reservoir(arg, tag)
        else:
            z = shell(arg, "apart" if half else tag, 4 if half else 1)[0]
        return z * (R * t * (0.5 if half else 1))
    j = int(tag[-1])
    u = x[j % 3] if j < 3 else 1 - x[j % 3]
    b = np.eye(3)[j % 3] * (1 if j < 3 else -1)
    p = x.prod()
    v = p / x
    h = p * (1 - np.eye(3)) / np.outer(x, x)
    a = p * (1 + u)
    g = v * (1 + u) + p * b
    H = h * (1 + u) + np.outer(b, v) + np.outer(v, b)
    if tag.startswith("log"):
        return Derivative(
            -np.log1p(-a),
            g / (1 - a),
            H / (1 - a) + np.outer(g, g) / (1 - a) ** 2,
            0.0,
            0.0,
        ) * (R * t)
    return Derivative(a, g, H, 0.0, 0.0) * (R * t * 6 * np.log(6 / 5))


@lru_cache(None)
def reservoir(arg, tag):
    # All edges involving an outsider are equivalent and are lumped into one bin.
    from edges import layout

    x = np.array(arg[:3])
    mat, M, c = layout(3, "apart" if tag == "half" else tag)
    J = mat @ x
    r = J @ x / 2
    r = np.r_[r, 1 - r.sum()]
    J = np.vstack((J, -J.sum(0)))
    mat = np.concatenate((mat, -mat.sum(0)[None]))
    M = np.c_[M, np.zeros(len(M))]
    if tag == "half":
        c = c * 4
    l = np.zeros(len(r))
    for step in range(60):
        q = r * np.exp(l)
        p = c * np.exp(M @ np.log(q))
        S = q.sum()
        Z = S**3 + p.sum()
        d = 3 * q * S * S + p @ M
        H = 6 * S * np.outer(q, q) + 3 * S * S * np.diag(q) + M.T @ (p[:, None] * M)
        if tag == "free":
            f = -np.log(Z)
            v = -d / (Z * r)
            h = (np.outer(d, d) / Z - H + np.diag(d)) / (Z * np.outer(r, r))
            break
        if max(abs(d - 3 * r) / r) < 2e-11:
            f = 3 * r @ l
            v = 3 * l
            h = 9 * np.linalg.inv(H) - np.diag(3 / r)
            break
        dl = np.linalg.solve(H, d - 3 * r)
        l -= dl / max(1, max(abs(dl)) / 2)
    else:
        raise RuntimeError("edge did not converge")
    return Derivative(
        f, J.T @ v, J.T @ h @ J + np.einsum("k,kij->ij", v, mat), 0.0, 0.0
    )


@dataclass(frozen=True)
class Rule(Canonical):
    parts: tuple
    pairs: tuple = ()

    def calc(self, s, a, x, t):
        z = tr.BASE.state(s, a, x, t)
        for key in self.pairs:
            if applies(key, s, a):
                z = z + (Curve(key, "SL").state(s, a, x, t) - Model().state(s, a, x, t))
        for ix, tri in indices(s):
            k = self.parts[tr.KEYS.index((tri, a))]
            if k == "none":
                continue
            f = (
                energy(k, x[ix], t)
                if k in MOTIFS + SMALL
                else tr.atom(x[ix], k, tri, a, t)
            )
            z.g += f.g
            z.v[ix] += f.v
            z.h[np.ix_(ix, ix)] += f.h
            z.enthalpy += f.enthalpy
            z.cp += f.cp
        return z

    def local(self, s, a):
        return tuple(
            self.parts[tr.KEYS.index((tri, a))] for ix, tri in indices(s)
        ), tuple(k for k in self.pairs if applies(k, s, a))


def library():
    ms = {}
    cost = {}
    rows = []
    seen = {}

    def add(name, parts, binname, c):
        m = Rule(tuple(parts), keys(binname))
        key = seen.setdefault(m, name)
        if name == key:
            ms[name] = m
            cost[name] = c
        else:
            cost[key] = min(cost[key], c)
        rows.append(
            dict(
                expression=name,
                unique=key,
                entries=c,
                binary=binname,
                **{"-".join(k): v for k, v in zip(tr.KEYS, m.parts)},
            )
        )

    for k in MOTIFS:
        add("all_" + k, [k] * 20, "old", 8 + (k != "none") + 2 * (k not in SMALL))
        for sign in [True, False]:
            add(
                ("pos_" if sign else "neg_") + k,
                [
                    k if bool(features(*q)["net"] > 0) == sign else "none"
                    for q in tr.KEYS
                ],
                "old",
                10 + 2 * (k not in SMALL),
            )
    for parent in ["bare", "archive"]:
        for b in BINS:
            for hi in MOTIFS:
                for lo in SMALL:

                    def leaf(q):
                        if features(*q)["net"] > 0:
                            return hi if features(*q)["elastic"] > 0 else lo
                        return "none" if parent == "bare" else OPS.get(q, "none")

                    c = (
                        (8 if parent == "bare" else 10)
                        + 2
                        + (hi != "none")
                        + (lo != "none")
                        + 2 * (hi not in SMALL)
                        + 3 * (lo not in MOTIFS)
                        + 4 * len(keys(b))
                    )
                    add("_".join([parent, b, hi, lo]), map(leaf, tr.KEYS), b, c)
    return ms, cost, rows


def solve(task):
    i, (parts, pairs) = task
    q = DATA[i]
    s, a = q.s, q.a
    labels = ["none"] * 20
    for k, (_, tri) in zip(parts, indices(s)):
        labels[tr.KEYS.index((tri, a))] = k
    m = Rule(tuple(labels), pairs)
    t, k = upper(m, s, a, np.array(q.x))
    return task, t - q.t


def screening(ms, cost, E):
    summary = []
    w = {}
    r = [
        z
        for z in read(D9.parent / "cycle6/results/refined_witness.csv")
        if z["T"] == "904.15"
        and z["degree"] == "5"
        and z["base"] == "study38"
        and z["solid"] == "2500"
    ]
    for name, m in ms.items():
        q = DATA[524]
        s, a = q.s, q.a
        t = q.t + 10
        key = m.local(s, a)
        if key not in w:
            x = np.array(q.x)
            e = ps.states(s, a, m(s, a, x, t), t)
            B = 0
            for z in r:
                y, v = [np.array([float(z[l + k]) for k in s]) for l in ("x", "v")]
                if z["trial"] == "curvature":
                    off = -v @ m.state(s, a, y, t).h @ v - R * t * sum(v * v / y)
                else:
                    off = sum(e[k][0] * f for k, f in zip(s, y))
                    if y[1] > 0:
                        off -= R * t * y[1:] @ np.log(y[1:]) + 2500 * y[1] * y[2]
                B += float(z["weight"]) * off
            w[key] = B, max(f for f, _ in e.values())
        B, drive = w[key]
        err = E[name]
        dz = DATA[751].t - DATA[15].t + err[751] - err[15]
        summary.append(
            dict(
                entries=cost[name],
                bound=B,
                drive=drive,
                contrast_K=dz,
                **all_metrics(err, name, "full", E["study38"]),
            )
        )
    save(OUT / "screen.csv", summary)


def selection(E, cost, folder):
    names = ["study38"] + sorted(set(E) - {"study38"})
    X = np.array([[E[n][i] for i in IDS] for n in names])
    systems = np.array([DATA[i].s + "-" + DATA[i].a for i in IDS])
    costs = np.array([cost[n] for n in names])

    def rank(mask):
        z = abs(X[:, mask])
        s = systems[mask]
        blocks = [z[:, s == k] for k in sorted(set(s))]
        U = np.stack([b.max(1) for b in blocks], 1)
        peak = U.max(1)
        tail = np.sort(U, axis=1)[:, -4:].mean(1)
        eq = np.sqrt(np.mean([np.mean(b * b, 1) for b in blocks], axis=0))
        elig = (
            (peak < peak[0] - 1e-7)
            & (eq <= eq[0] + 1e-7)
            & ~((U >= 10) & (U[0] < 10)).any(1)
            & ~((z > 40) & (z[0] <= 40)).any(1)
        )
        order = np.lexsort(
            (
                np.arange(len(names)),
                costs,
                np.round(np.mean(z * z, 1), 6),
                eq.round(6),
                tail.round(6),
                peak.round(6),
            )
        )
        return dict(
            raw=names[order[0]],
            guarded=names[next((j for j in order if elig[j]), 0)],
            forced=names[next(j for j in order if j)],
        )

    rows = []
    tab = []
    print(folder.name, rank(np.ones(len(IDS), bool)), flush=True)
    for axis in ["system", "source", "provenance", "halide", "cation"]:
        gr = {} if axis == "cation" else groups(axis)
        pooled = {}
        freq = {}
        for k in sorted(set(gr.values())) if gr else ORDER:
            mask = np.array([gr[i] == k if gr else k in DATA[i].s for i in IDS])
            for typ, n in rank(~mask).items():
                held = {i: E[n][i] for i, q in zip(IDS, mask) if q}
                rows.append(
                    dict(
                        axis=axis,
                        group=k,
                        method=typ,
                        **all_metrics(held, n, "held", E["study38"]),
                    )
                )
                pooled.setdefault(typ, {}).update(held)
                freq.setdefault(typ, Counter())[n] += 1
        if gr:
            for typ, held in pooled.items():
                tab.append(
                    dict(
                        axis=axis,
                        method=typ,
                        choices=str(dict(freq[typ])),
                        **all_metrics(held, "selector", "held", E["study38"]),
                    )
                )
    folder.mkdir(exist_ok=True)
    save(folder / "folds.csv", rows)
    save(folder / "held.csv", tab)


def run():
    ms, cost, rows = library()
    save(OUT / "library.csv", rows)
    base = errors(D9.parent / "cycle7/results")["study38"]
    tasks = set()
    for s, a in set((q.s, q.a) for q in [DATA[i] for i in IDS]):
        ids = [i for i in IDS if (DATA[i].s, DATA[i].a) == (s, a)]
        locals = {m.local(s, a) for m in ms.values()}
        tasks.update((i, k) for k in locals for i in ids if k != ((), ()))
    print(len(ms), len(tasks), flush=True)
    with Pool(3) as pool:
        roots = dict(pool.map(solve, sorted(tasks)))
    save(
        OUT / "roots.csv",
        [
            dict(id=i, nodes=" ".join(p), pairs=str(b), error_K=v)
            for (i, (p, b)), v in roots.items()
        ],
    )
    E = {"study38": base}
    for n, m in ms.items():
        E[n] = {i: roots.get((i, m.local(DATA[i].s, DATA[i].a)), base[i]) for i in IDS}
    cost["study38"] = 10
    screening(ms, cost, E)
    for label, lim in [("compact", 10), ("diagnostic", 100)]:
        selection({k: v for k, v in E.items() if cost[k] <= lim}, cost, OUT / label)


if __name__ == "__main__":
    run()
