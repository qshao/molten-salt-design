"""Closed-feed shape tests along the design path, independent of digit rounding."""

import multiprocessing as mp
from context42 import OUT, fmt, save
from direction42 import DIRECTION  # noqa:F401
from lattice42 import last
from coex42 import start
from shared42 import binary_start
import numpy as np


def section(p):
    name, W = p
    tab = []
    for j in range(151):
        n = j / 500
        x = np.array([0.592 * (1 - n), n, 0.408 * (1 - n)])
        if j == 0:
            x = x[[0, 2]]
            s = "LK"
            bot, liq = binary_start(name, s, x, W)
            k = 2
        else:
            s = "LNK"
            a = start(name, W, x)
            k = len(a["Y"])
            bot = a["t"]
            liq = a["x"]
            assert a["gap"] < 0.0001 and a["curvature"] > 0 and min(a["w"]) >= -1e-7
        t, y = last(name, s, x, W)
        assert t >= bot - 1.0e-6
        ph = s[np.argmax(y)]
        tab.append(
            dict(
                name=name,
                W=W,
                n=n,
                x=fmt(x),
                onset=bot,
                incipient=fmt(liq),
                k=k,
                top=t,
                span=t - bot,
                branch=ph,
                y=fmt(y),
            )
        )
    return tab


def turns(data):
    v = np.diff(data)
    v = np.sign(v[np.abs(v) > 1e-6])
    return sum(v[1:] != v[:-1])


def main():
    with mp.Pool(4) as p:
        rows = p.map(
            section,
            [
                (n, w)
                for n in ["smallS", "smallH", "38", "full1"]
                for w in [100000, 24700]
            ],
        )
    save(OUT / "sections.csv", [r for q in rows for r in q])
    stats = []
    for data in rows:
        n = data[0]["name"]
        w = data[0]["W"]
        on = min(data, key=lambda r: r["onset"])
        top = min(data, key=lambda r: r["top"])
        switches = " ".join(
            str(r["n"]) + "-" + r["branch"]
            for j, r in enumerate(data)
            if j == 0 or r["branch"] != data[j - 1]["branch"]
        )
        stats.append(
            dict(
                name=n,
                W=w,
                low=on["onset"],
                nlow=on["n"],
                top=top["top"],
                ntop=top["n"],
                turns_low=turns([q["onset"] for q in data]),
                turns_top=turns([q["top"] for q in data]),
                switches=switches,
                triple=min([r["n"] for r in data if r["k"] == 3], default=""),
            )
        )
        print(stats[-1], flush=True)
    save(OUT / "section_stats.csv", stats)


if __name__ == "__main__":
    main()
