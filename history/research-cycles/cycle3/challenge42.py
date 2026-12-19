"""Sensitivity to the alternative published solid, composition rounding and heating offsets."""

import multiprocessing as mp
from itertools import permutations
import numpy as np
from context42 import save, OUT, fmt, read
from direction42 import DIRECTION
from path42 import records
from shared42 import data
from lattice42 import MODELS, last, pure
from coex42 import start
from basin42 import metrics
from certify42 import assess


def model(name):
    W = 24700
    rx, tests, hist = data((name, W))
    for q in rx:
        x = np.fromstring(q["x"], sep="/")
        x /= sum(x)
        d = MODELS[name]("LNK", "Cl", x, float(q["t"])) + pure("LNK", float(q["t"]))
        assert int(q["valid"])
        q.update(assess(float(q["t"]), W, d))
    obs = [(q["id"], q["s"], q["e"]) for q in hist]
    base = [
        q
        for q in read(OUT / "basin_temperatures.csv")
        if q["model"] == "38" and int(q["W"]) == W and q["te"]
    ]
    b = [("B" + q["id"], "LK", float(q["e"])) for q in base]
    a = [
        (q["id"] + "_" + k, q["s"], q[k])
        for q in tests
        if q["id"].startswith("Lu")
        for k in ["e_onset", "e_upper"]
        if q[k] != ""
    ]
    c = [(q["id"], q["s"], q["e_onset"]) for q in tests if q["id"].startswith("Ding")]
    summary = []
    for n, y in [
        ("LuT", [q for q in a if q[1] == "LNK"]),
        ("Lu", a),
        ("old", obs),
        ("Basin", b),
        ("Ding", c),
        ("all", obs + a + b),
    ]:
        summary.append(
            dict(model=name, W=W, panel=n, **metrics(y, 2 if n == "Basin" else None))
        )
    return rx, tests, hist, summary


def loc(p):
    name, record = p
    i, s, x, h, t, c = record
    W = 100000
    details = []
    for j, dp in enumerate([(0, 0, 0)] + list(permutations([0.0, 0.005, -0.005]))):
        z = x + dp
        lo = start(name, W, z)
        val, y = last(name, s, z, W)
        assert val >= lo["t"] - 1e-6
        for tag, r, o in [("lower", lo["t"], h), ("upper", val, t)]:
            if o is None:
                continue
            e = r - o
            details.append(
                dict(
                    name=name,
                    id=i,
                    endpoint=tag,
                    shift=j,
                    feed=fmt(z),
                    t=r,
                    obs=o,
                    e=e,
                    peak2=abs(e) + 2,
                    pass10=int(abs(e) < 10),
                    pass2=int(abs(e) + 2 < 10),
                    y=fmt(y) if tag == "upper" else "|".join(fmt(u) for u in lo["Y"]),
                )
            )
    return details


def main():
    with mp.Pool(4) as p:
        a = p.map(model, list(DIRECTION))
        b = p.map(
            loc,
            [
                (n, q)
                for n in ["smallS", "smallH", "38", "thermal1", "full1"]
                for q in records()
                if q[0].startswith("LuT")
            ],
        )
    for i, tag in enumerate(["rx", "tests", "hist", "scores"]):
        save(OUT / ("soft_" + tag + ".csv"), [v for r in a for v in r[i]])
    allrows = [v for q in b for v in q]
    save(OUT / "sensitivity_points.csv", allrows)
    table = []
    for q in b:
        for k in ["upper", "lower"]:
            y = [r for r in q if r["endpoint"] == k]
            if not y:
                continue
            e = np.asarray([r["e"] for r in y])
            table.append(
                dict(
                    name=y[0]["name"],
                    id=y[0]["id"],
                    event=k,
                    nominal=e[0],
                    low=e.min(),
                    high=e.max(),
                    stress=max(abs(e)),
                    calibration=abs(e[0]) + 2,
                    combined=max(abs(e)) + 2,
                )
            )
    save(OUT / "sensitivity.csv", table)
    for t in [v for q in a for v in q[3] if v["panel"] in ("LuT", "all")]:
        print(t["model"], t["panel"], round(t["peak"], 2), t["pass10"])
    for n in sorted(set(q["name"] for q in table)):
        rows = [q for q in table if q["name"] == n]
        print(
            n,
            *(
                str(sum(abs(q[j]) < 10 for q in rows))
                + "/"
                + str(round(max(abs(q[j]) for q in rows), 2))
                for j in ["nominal", "calibration", "stress", "combined"]
            ),
        )


if __name__ == "__main__":
    main()
