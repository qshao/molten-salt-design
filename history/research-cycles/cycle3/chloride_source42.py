"""Manual readings of Kang et al. (2022) figures. Preserve printed units."""

from context42 import OUT, save, DATA
import numpy as np

# Figure 7 open circles only, upper boundary. Endpoints and invariant omitted.
old = [
    (176.5, 131.5),
    (243.5, 165.5),
    (316.5, 206.5),
    (383.5, 244.5),
    (418.5, 265.5),
    (499.5, 272.5),
    (545.5, 248.0),
    (623.0, 210.5),
    (678.5, 186.5),
]
# First partly obscured at x~.12. Report each location and overlap.
x8 = [
    124.5,
    155.5,
    186.5,
    217.5,
    249.5,
    280.5,
    311.5,
    342.5,
    373.5,
    404.5,
    436.0,
    466.5,
    498.0,
    529.5,
    560.5,
    591.5,
    622.5,
    653.5,
    684.5,
]
y8 = [
    103.5,
    179.5,
    245.5,
    301.5,
    348.5,
    386.5,
    415.5,
    435.0,
    446.0,
    448.0,
    441.5,
    426.5,
    403.5,
    372.5,
    332.5,
    285.5,
    230.0,
    167.0,
    96.5,
]
a9 = [
    (165.9, 430.9),
    (356.5, 305),
    (419.9, 270.5),
    (466.5, 211.9),
    (530.7, 201.2),
    (578.2, 155.1),
]


def figure(which):
    pts, frame, scale, offset = {
        7: (old, (96.0, 749.5, 15.5, 493.0), (1.0, -600.0), (0.0, 1173.15)),
        8: (list(zip(x8, y8)), (94.0, 716.0, 18.5, 475.0), (1.0, -900.0), (0.0, 0.0)),
        9: (a9, (87.5, 720.5, 16.5, 477.5), (0.4, -0.4), (0.6, 1.0)),
    }[which]
    a, b, c, d = frame
    dx, dy = scale[0] / (b - a), scale[1] / (d - c)
    for j, (px, py) in enumerate(pts):
        x = offset[0] + dx * (px - a)
        v = offset[1] + dy * (py - c)
        yield dict(
            figure=which,
            symbol=j + 1,
            px=px,
            py=py,
            abscissa="Na" if which == 9 else "Rb",
            x=x,
            value=v,
            x_Rb=x if which != 9 else 1 - x,
            dx_pixel=dx,
            dy_pixel=dy,
            units={7: "K", 8: "kJ/mol printed", 9: "aNa"}[which],
        )


def main():
    save(OUT / "chloride_symbols.csv", [q for i in (7, 8, 9) for q in figure(i)])
    rows = []
    for i, q in enumerate(figure(7), 486):
        r = DATA[i]
        assert r.s == "NR" and r.source == "136"
        rows.append(
            dict(
                id=i,
                x_ledger=r.x[1],
                x_replot=q["x"],
                T_ledger=r.t,
                T_replot=q["value"],
                dx=q["x"] - r.x[1],
                dT=q["value"] - r.t,
                obscured=int(i == 486),
            )
        )
    save(OUT / "chloride_history.csv", rows)
    print(np.max(np.abs([[r["dx"], r["dT"]] for r in rows[1:]]), axis=0))


if __name__ == "__main__":
    main()
