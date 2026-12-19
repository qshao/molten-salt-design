"""Distinguish a discontinuous crystal switch from a change of majority cation."""

import multiprocessing as mp
import numpy as np
from context42 import OUT, save, read, fmt
import lattice42 as lattice
from coex42 import triple
import direction42  # noqa: F401
from fractions42 import temperature
from path42 import records
from certify42 import assess


def scan(pair):
    name, W = pair
    u = [
        q for q in read(OUT / "sections.csv") if q["name"] == name and int(q["W"]) == W
    ]

    def point(n):
        x = np.array([0.592 * (1 - n), n, 0.408 * (1 - n)])
        t, y = lattice.last(name, "LNK", x, W)
        return (n, t, y, x)

    tab = []
    for r, q in zip(u, u[1:]):
        if r["n"] == "0.0":
            continue
        y0 = np.fromstring(r["y"], sep="/")
        y1 = np.fromstring(q["y"], sep="/")
        if max(abs(y0 - y1)) < 0.05:
            if r["branch"] == q["branch"]:
                continue

            def mark(q):
                return int(np.argmax(q[2]))
        else:

            def mark(q):
                return float((q[2] - 0.5 * (y0 + y1)) @ (y0 - y1)) > 0

        left, right = point(float(r["n"])), point(float(q["n"]))
        for j in range(25):
            mid = point(0.5 * (left[0] + right[0]))
            if mark(mid) == mark(left):
                left = mid
            else:
                right = mid
        n, t, y, x = mid
        delta = max(abs(left[2] - right[2]))
        d = lattice.MODELS[name]("LNK", "Cl", x, t) + lattice.pure("LNK", t)
        roots = lattice.wells(d, t, W, 1200)
        v = assess(t, W, d)
        amount = sum(abs(a) < 1.0e-4 for a, z in roots)
        assert (delta > 0.01) == (amount >= 2), (name, W, n, delta, amount)
        tab.append(
            dict(
                name=name,
                W=W,
                from_y=fmt(left[2]),
                to_y=fmt(right[2]),
                n=n,
                T=t,
                jump=delta,
                phases=amount,
                minimum=v["minimum"],
            )
        )
    return tab


def changes(n):
    f = lattice.NK

    def values():
        triple.cache_clear()
        return [(q["id"], q["case"], q["T"]) for q in compare(n)]

    a = values()
    try:
        lattice.NK = lambda t, legacy=False: f(t, True)
        b = values()
    finally:
        lattice.NK = f
        triple.cache_clear()
    assert [v[:2] for v in a] == [v[:2] for v in b]
    return [
        dict(name=n, id=i, event=k, updated=t, legacy=u, shift=t - u)
        for (i, k, t), (_, _, u) in zip(a, b)
    ]


def compare(name):
    from context42 import DATA, IDS
    from coex42 import start

    for i in IDS:
        q = DATA[i]
        if q.a != "Cl" or q.s not in ["NK", "LNK"]:
            continue
        yield dict(
            id=i, case="last", T=lattice.last(name, q.s, np.array(q.x), 100000)[0]
        )
    for i, s, x, h, t, c in records():
        if s != "LNK":
            continue
        yield dict(id=i, case="first", T=start(name, 100000, x)["t"])
        yield dict(id=i, case="last", T=lattice.last(name, s, x, 100000)[0])


def main():
    names = ["38", "smallS", "smallH", "full1"]
    with mp.Pool(4) as p:
        rows = [
            q
            for a in p.map(scan, [(n, w) for n in names for w in [24700, 100000]])
            for q in a
        ]
        shifts = [q for a in p.map(changes, names) for q in a]
    save(OUT / "switches.csv", rows)
    save(OUT / "logarithm.csv", shifts)
    print(len(rows), max(abs(q["shift"]) for q in shifts))
    photos = []
    for n in names:
        for i, s, x, *_ in records():
            if i not in ["Ding5", "Ding15", "Ding19"]:
                continue
            for t in [350.75, 362.37, 365.32, 370.02]:
                a = temperature(n, s, x, 100000, t + 273.15)
                photos.append(dict(name=n, id=i, degC=t, remaining=1 - a["liq"], **a))
    save(OUT / "fig8.csv", photos)


if __name__ == "__main__":
    main()
