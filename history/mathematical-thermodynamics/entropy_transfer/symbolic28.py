"""An explicit symbolic network driven by the probability of a crowded shell."""

from dataclasses import replace
from itertools import combinations, product
from math import comb
from functools import lru_cache
import numpy as np
from numpy.polynomial import Polynomial
from base28 import R, read, save, metrics
from fields28 import isolated, sym, outer
from electronic import D, EH, CODES
from pathscores import MAIN, groups, controls4, screen, K4, host, phase
from vapor28 import T, feed, U, pure
from competition import highest
from plane28 import cost, stress, excess, T3
from quaternary import lever
from separate28 import Z
from portion28 import EXACT

A = np.array([18.8, 44.9, 138.8, 151.1])
B = np.array([1.974, 1.927, 2.043, 1.874])
SPRING = EH * A * B**2 * np.exp(-B * D)


def strain(i, j, k):
    a, b, c = SPRING[[i, j, k]]
    r = (a * D[i] + c * D[k]) / (a + c)
    return 0.5 * (a + c) * b / (a + b + c) * (r - D[j]) ** 2


@lru_cache(None)
def gate(n):
    z = Polynomial([0.0, 1.0])
    q = sum(comb(4, r) * z**r * (1 - z) ** (4 - r) for r in range(n, 5))
    return q, q.deriv(), q.deriv(2)


def tree(m, tag, x, second):
    _, mode, n, rank = m.response.split(":")
    assert mode in ("mix", "plus", "switch")
    g = gate(int(n))
    a, b, c = isolated(replace(m, response="large:optical:6"), tag, x, second)
    if tag != m.edges[0]:
        return a, b, c
    e = np.eye(len(m.sys))
    for i, j, k in combinations(range(len(m.sys)), 3):
        indices = [CODES.index(m.sys[r]) for r in (i, j, k)]
        val = strain(*indices)
        # Subtract the existing channel if crowding replaces that branch.
        # Isolated contrast for this ordered triplet only.
        from fields28 import FIELD, KE, CRYSTAL

        coeff = -KE * CRYSTAL[m.ids[k]] * (FIELD[m.ids[i]] - FIELD[m.ids[j]]) ** 2
        z = Polynomial([0.0, 1.0])
        old = coeff * z * (1 - z) ** 4
        new = 0 * z if mode == "mix" else 6 * val * int(rank) * z / 3
        delta = new if mode == "plus" else new - old
        s = x[..., k]
        p, r, t = [q(s) for q in g]
        v = delta(s)
        dv = delta.deriv()(s)
        w = x[..., i] * x[..., j]
        dw = x[..., i, None] * e[j] + x[..., j, None] * e[i]
        u = p * v
        du = (r * v + p * dv)[..., None] * e[k]
        a += w * u
        b += w[..., None] * du + u[..., None] * dw
        if second:
            h = t * v + 2 * r * dv + p * delta.deriv(2)(s)
            c += (
                (w * h)[..., None, None] * outer(e[k], e[k])
                + u[..., None, None] * sym(e[i], e[j])
                + sym(dw, du)
            )
    return a, b, c


def networks():
    yield "trace", MAIN
    for n in range(1, 5):
        for mode, rank in [("mix", 1), *product(("plus", "switch"), (1, 3))]:
            name = f"{mode}{n}_{rank}"
            yield name, replace(MAIN, response=f"tree:{mode}:{n}:{rank}")


NETS = dict(networks())


def main():
    save(
        "springs",
        "i j k k1 k2 k3 cost",
        [
            [*[CODES[i] for i in v], *SPRING[list(v)], strain(*v)]
            for v in combinations(range(4), 3)
        ],
    )
    results = []
    checks = []
    cases = []
    for name, q in networks():
        c = q.crust("LNKC")
        status, tie, _ = lever(c, feed(np.array([0.01, 0.03, 0.05, 0.10])))
        low = tie["t"] if status == "ok" else np.nan
        hot = highest(c.prepare(np.stack([EXACT, feed(0.1)])), lo=550.0, scan=True)[0]
        mu = c.model.build(feed(U)).partials(T)[0, -1]
        a, b = pure(T)
        z = U * np.exp(mu / (R * T))
        p = a * z + 2 * b * z * z
        d = cost(c, 659.15, np.array([Z]))
        g = stress(c, 659.15, T3, 25000.0)
        inc = excess(c.model, 659.15, np.array([g[2]]))[1][0]
        hh = {}
        for lab, x, y, h, w in groups(q, "kohler"):
            hh.setdefault(lab, []).append((h - y) / w)
        r = np.concatenate(list(hh.values()))
        u = controls4(q)
        sh = []
        for k in K4:
            s = screen(q.crust(k))
            checks.append([name, k, *s])
            sh.append([s[6], s[12], s[5], s[2], s[3], s[-3]])
        v = np.array(sh)
        results.append(
            [
                name,
                c.model.count,
                *metrics(r)[::4],
                max(metrics(j)[0] for j in hh.values()),
                *u,
                status,
                low,
                *hot,
                mu,
                p,
                d[0],
                d[4][0],
                inc,
                *v[:, :3].min(0),
                *v[:, 3:].sum(0),
            ]
        )
        if status == "ok":
            h = host(q)[0]
            f = phase(q)
            m = h[:, 8] == 1
            ok = abs(f[:, -2] - 0.52) <= 0.018
            hi = abs(f[:, -4] - 729.5) <= 3.0
            cases.append(
                [
                    name,
                    sum(m),
                    h[:, 1].max(),
                    sum(h[:, 2] > 1.5),
                    sum(ok),
                    sum(hi),
                    sum(m & ok & hi),
                    *[
                        val
                        for col in [f[:, 4], f[:, -4], f[:, -2]]
                        for val in (col.min(), col.max())
                    ],
                ]
            )
    save(
        "network",
        "model count rms peak group_max LK_rms LK_max small_rms small_max panels_rms panels_max LKC status onset INL hot mu p face gap increment kmin exposed cp missing multi reversed",
        results,
    )
    save("network_shape", list(read("shell_shape")[0]), checks)
    save("network_grid", list(read("shell_scenarios")[0]), cases)
    for suffix in ("", "_expanded"):
        rows = []
        for t in (651.75, 659.15, 661.55):
            b = [
                r
                for r in read("witness" + suffix)
                if float(r["T"]) == t and not r["model"].endswith("_open")
            ]
            rows.append(
                [
                    len(b),
                    t,
                    max(float(r["d"]) for r in b),
                    max(float(r["d_high"]) for r in b),
                ]
            )
        save("pointwise" + suffix, "laws T center all_cases", rows)


if __name__ == "__main__":
    main()
