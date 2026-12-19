"""Structural selection using training curves only. All energies are frozen."""

from functools import lru_cache
from itertools import product
from dataclasses import replace
import numpy as np
from grammar33 import SYS, MAIN, TREES, N, network, save, read, pressure, feed, FEED
from screen33 import physical_grid, correction_array

ZERO = (0, 0, 0)
COST = np.array([q.cost for q in TREES])


def metrics(e):
    return np.stack([np.sqrt(np.mean(e**2, axis=-1)), np.max(abs(e), axis=-1)], axis=-1)


class Check:
    def __init__(self):
        self.good = np.zeros((3, N), bool)
        for r in read("physics"):
            self.good[SYS.index(r["system"]), int(r["id"])] = int(r["usable"])
        self.grid = list(physical_grid("LNKC", range(3)))
        self.base = MAIN.crust("LNKC").model.build(FEED).partials(900.0)[0, -1]
        self.delta = np.stack(
            [
                correction_array(f, FEED)[:, -1]
                * [e.energy(f, 900.0)[0] for e in TREES]
                for f in range(3)
            ]
        )
        self.rows = []

    @lru_cache(None)
    def valid(self, ids):
        if not self.good[range(3), ids].all():
            return False
        p = pressure(self.base + self.delta[range(3), ids].sum())
        low = high = np.nan
        v = c = np.inf
        for _, _, a, b, terms in self.grid:
            h = a + sum(terms[f][0][i] for f, i in enumerate(ids))
            cp = b + sum(terms[f][1][i] for f, i in enumerate(ids))
            v = min(v, np.linalg.eigvalsh(h).min())
            c = min(c, cp.min())
        if 0.502 <= p <= 0.538 and v > 0 and c > 0:
            hot = replace(network(ids), fast=True).crust("LNKC").prepare(feed(0.1))
            low = max(hot(726.5))
            high = max(hot(732.5))
        ok = low >= 0 >= high
        self.rows.append([*ids, p, v, c, low, high, int(ok)])
        return ok


def options(f, i):
    return (i,) * 3 if f == 3 else tuple(i if j == f else 0 for j in range(3))


def choose(err, mask, allowed, tolerance=0.0):
    ix = np.flatnonzero(allowed)
    assert ix[0] == 0 and mask.any()
    s = metrics(err[ix][:, mask])
    q = s / s[0]
    risk = q.max(1)
    # Risk expressed on the trace training RMS scale in kelvin.
    ok = np.flatnonzero((risk - risk.min()) * s[0, 0] <= tolerance)
    return int(ix[min(ok, key=lambda j: (COST[ix[j]], risk[j], q[j].mean(), ix[j]))])


def data(rows, cut):
    keep = [q for q in rows if q["system"] != "LNC" or q["cut"] == cut]
    base = [q for q in keep if q["id"] == "0"]
    keys = {(r["system"], r["row"]): k for k, r in enumerate(base)}
    assert len(keys) == len(base) == 70
    e = np.full((N, 70), np.nan)
    d = e.copy()
    for r in keep:
        j = int(r["id"])
        k = keys[r["system"], r["row"]]
        e[j, k] = float(r["residual"])
        d[j, k] = float(r["outside"])
    return (
        base,
        e,
        d,
        np.array([SYS.index(r["system"]) for r in base]),
        np.array([r["panel"] for r in base]),
    )


def local(check, e, train, f, allowed, tol):
    picks = tuple(choose(e, train & (f == j), allowed[j], tol) for j in range(3))
    if check.valid(picks):
        return picks

    def score(ids):
        s = metrics(e[np.array(ids)[f[train]], train]) / metrics(e[0, train])
        return s.max(), s.mean(), sum(COST[list(ids)])

    return min(
        (ids for ids in product(*[(0, j) for j in picks]) if check.valid(ids)),
        key=score,
    )


def main():
    check = Check()
    eligible = np.array(
        [[check.valid(options(f, j)) for j in range(N)] for f in range(4)]
    )
    print("eligible", eligible.sum(1), flush=True)
    rows = read("predictions")
    summary = []
    folds = []
    detail = []
    breakdown = []
    for cut in ["S5", "printed"]:
        base, e, d, f, labs = data(rows, cut)
        allpoints = f >= 0

        def report(method, group, selector):
            ids = np.full(len(f), -1)
            for k in np.unique(group):
                test = group == k
                train = ~test if len(np.unique(group)) > 1 else allpoints
                node = selector(train)
                assert check.valid(node)
                ids[test] = np.array(node)[f[test]]
                err = e[ids[test], test]
                folds.append(
                    [
                        cut,
                        method,
                        k,
                        *node,
                        train.sum(),
                        test.sum(),
                        *metrics(err),
                        *metrics(e[0, test]),
                    ]
                )
            assert (ids >= 0).all()
            err = e[ids, np.arange(len(f))]
            out = d[ids, np.arange(len(f))]

            def stats(m):
                return [
                    m.sum(),
                    *metrics(err[m]),
                    (abs(err[m]) > 50).sum(),
                    *metrics(out[m]),
                    (out[m] == 0).sum(),
                ]

            summary.append([cut, method, *stats(allpoints)])
            for j, s in enumerate(SYS):
                breakdown.append([cut, method, s, *stats(f == j)])
            for j, r in enumerate(base):
                detail.append(
                    [
                        cut,
                        method,
                        SYS[f[j]],
                        labs[j],
                        ids[j],
                        r["row"],
                        r["T"],
                        float(r["T"]) + err[j],
                        err[j],
                        out[j],
                    ]
                )

        every = np.array(["all"] * len(f))
        report("trace", every, lambda train: ZERO)
        for tag, allowed, tol in [
            ("leaf", eligible & np.array([q.op == "leaf" for q in TREES]), 0.0),
            ("tree", eligible, 0.0),
            ("simple", eligible, 1.0),
        ]:

            def common(train):
                return (choose(e, train, allowed[3], tol),) * 3

            def faces(train):
                return local(check, e, train, f, allowed, tol)

            report(tag + "_system", np.array(SYS)[f], common)
            report(tag + "_shared", labs, common)
            report(tag + "_local", labs, faces)
            report(tag + "_full", every, faces)
    fields = "n rms peak over50 outside_rms outside_peak overlap"
    save(
        "preflight",
        "LNC LKC NKC p min_eigen min_Cp low_drive high_drive eligible",
        check.rows,
    )
    save("scores", "cut method " + fields, summary)
    save("by_system", "cut method system " + fields, breakdown)
    save(
        "folds",
        "cut method block LNC LKC NKC train test rms peak base_rms base_peak",
        folds,
    )
    save(
        "held",
        "cut method system panel id row observed prediction residual outside",
        detail,
    )


if __name__ == "__main__":
    main()
