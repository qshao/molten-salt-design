"""Ablations for the NC term and a local graphical sensitivity check."""

import numpy as np
from network34 import g, sc, read, save, model, installed
from audit34 import EDGES, models31, compare, patch, replace, metrics
from panels28 import value


def main():
    ctrls = ["zero_none_screen", "SP_trans_screen"]
    controls = []
    slope = []
    system = []
    for nc in (*EDGES, *ctrls):
        edge = replace(g.MAIN, nc=nc)
        with patch.object(models31, "MAIN", edge):
            m = model(0)
            c = m.crust("NC")
            inputs = [q for q in read("binary") if q["edge"] == "SP"]
            z = np.array([float(r["xNa"]) for r in inputs])
            temp = g.highest(
                c.prepare(np.column_stack([z, 1 - z])), lo=550.0, scan=True
            )[0]
            err = temp - np.array([float(r["T"]) for r in inputs])
            r = np.linspace(0.01, 0.99, 99)
            x = np.column_stack([r, 1 - r])
            bulk = c.model.build(np.array([0.5, 0.5])).bulk(1000.0)
            curvature = min(
                c.model.m.build(x, second=True).curvature(t).min()
                for t in (650.0, 900.0, 1150.0)
            )
            p = g.pressure(m.crust("LNKC").model.build(g.FEED).partials(900.0)[0, -1])
            allvals = compare(m, [], [], [])
            controls.append(
                [nc, *metrics(err), *allvals[2:4], p, allvals[10], *bulk, curvature]
            )
            r = np.linspace(0.395, 0.405, 101)
            y = g.highest(c.prepare(np.column_stack([r, 1 - r])), lo=550.0, scan=True)[
                0
            ]
            slope.append([nc, np.abs(np.diff(y) / np.diff(r)).max()])
            for s in g.SYS:
                f = g.SYS.index(s)
                q = [v for v in sc.panel(f) if v[2] == ("S5" if f == 0 else "printed")]
                x, t, _ = g.arrays(q)
                pred = g.highest(m.crust(s).prepare(x[:, 0]), lo=550.0, scan=True)[0]
                system.append([nc, s, len(q), *metrics(pred - t[:, 0])])
    save(
        "controls",
        "edge binary_rms binary_peak rms peak pressure hot10 G1000 H1000 Cp1000 min_binary_curvature",
        controls,
    )
    save("edge_systems", "edge system n rms peak", system)
    save("slopes", "edge max_abs_K_per_mole_fraction", slope)
    # Actual circle and square, digitization extremes only.
    pair = []
    for key, px, py in [("upper", 1355, 704), ("square", 1356, 827)]:
        ref = min(
            (q for q in inputs if q["source"] == key),
            key=lambda q: abs(float(q["xNa"]) - 0.4),
        )
        x = 1 - value(px, 236.5, 2101.5, 2.0)
        t = 800 + 500 * value(py, 1321.5, 19.5, 2.0)
        np.testing.assert_allclose([x[0], t[0]], [float(ref["xNa"]), float(ref["T"])])
        pair.append([key, x[0], x.min(), x.max(), t[0], t.min(), t.max()])
    save("near40", "source x x_min x_max T T_min T_max", pair)


if __name__ == "__main__":
    with installed():
        main()
