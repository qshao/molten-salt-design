"""Repeat the archived Table IV heat test under the new binary projections."""

from context42 import INPUT, OUT, save, read
from direction42 import DIRECTION  # noqa:F401
from lattice42 import MODELS
import numpy as np


def main():
    rows = []
    series = []
    for name in [
        "38",
        "SP",
        "full1",
        "odd1",
        "center1",
        "lead1",
        "freeze1",
        "enthalpy1",
        "thermal1",
        "smallS",
        "smallH",
    ]:
        obs = []
        for q in read(INPUT / "drop.csv"):
            x = np.array([float(q["xLi"]), float(q["xK"])])
            x /= x.sum()
            t, h, w = map(float, [q["T"], q["H"], q["width"]])
            s = MODELS[name].state("LK", "Cl", x, t)
            e = s.enthalpy - h
            obs.append(
                dict(
                    name=name,
                    K=x[1],
                    T=t,
                    H=h,
                    width=w,
                    calc=s.enthalpy,
                    Cpex=s.cp,
                    e=e,
                    outside=max(abs(e) - w, 0),
                    inside=int(abs(e) <= w),
                )
            )
        rows += obs
        d = [z["e"] for z in obs]
        series.append(
            dict(
                name=name,
                rms=np.mean(np.square(d)) ** 0.5,
                peak=max(abs(np.asarray(d))),
                inside=sum(z["inside"] for z in obs),
                peak_out=max(z["outside"] for z in obs),
            )
        )
        print(name, np.round(d, 1), round(series[-1]["rms"], 1), series[-1]["inside"])
    save(OUT / "caloric_check.csv", rows)
    save(OUT / "caloric_scores.csv", series)


if __name__ == "__main__":
    main()
