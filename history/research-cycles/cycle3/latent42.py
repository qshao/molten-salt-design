"""Allowed four-phase fraction interval and isothermal heat, per mole of feed."""

import numpy as np
from context42 import OUT, read, save, fmt
from certify42 import vec
from path42 import records
from fractions42 import temperature
import direction42  # noqa:F401


def main():
    table = []
    tests = []
    rows = [
        q
        for tag in (
            "tri_reactions",
            "shared_reactions",
            "directed_reactions",
            "soft_rx",
        )
        for q in read(OUT / (tag + ".csv"))
    ]
    for z in read(OUT / "reaction_check.csv"):
        name = z["model"]
        W = int(z["W"])
        if z["case"] != "triple":
            continue
        q = next(
            v
            for v in rows
            if v["name"] == name and v["W"] == z["W"] and v["case"] == "triple"
        )
        Y = np.array([vec(v) for v in q["Y"].split("|")])
        r = vec(q["w"])
        x = vec(q["x"])
        T = float(q["t"])
        assert np.max(abs(r @ Y - x)) < 1.0e-8
        for i, k, b, *_ in records():
            if k != "LNK":
                continue
            w = np.linalg.solve(Y.T, b)
            lo = max(0.0, max(w[r < 0] / r[r < 0]))
            hi = min(1.0, min(w[r > 0] / r[r > 0]))
            valid = hi > lo
            a = max(0, hi - lo)
            if valid:
                for f in [lo, hi]:
                    y = w - f * r
                    assert min(y) > -1.0e-9 and max(abs(b - f * x - y @ Y)) < 1.0e-8
            table.append(
                dict(
                    name=name,
                    W=W,
                    feed=i,
                    T=T,
                    system=fmt(b),
                    w=fmt(w),
                    lo=lo,
                    hi=hi,
                    uses=int(valid),
                    melt=a,
                    heat=a * float(z["H"]),
                )
            )
            if name in ["smallS", "full1", "38"] and W == 100000 and valid:
                for sign, target in [(-1, lo), (1, hi)]:
                    t = T + sign * 0.0002
                    st = temperature(name, k, b, W, t)
                    tests.append(
                        dict(
                            name=name,
                            feed=i,
                            side=sign,
                            T=t,
                            target=target,
                            calculated=st["liq"],
                            error=st["liq"] - target,
                            phase=st["phase"],
                            err=st["err"],
                        )
                    )
    assert (
        len(table) == 470
        and len(tests) == 44
        and max(abs(q["error"]) for q in tests) < 0.0002
    )
    save(OUT / "latent.csv", table)
    save(OUT / "latent_check.csv", tests)
    print(len(table), len(tests), max(abs(q["error"]) for q in tests))


if __name__ == "__main__":
    main()
