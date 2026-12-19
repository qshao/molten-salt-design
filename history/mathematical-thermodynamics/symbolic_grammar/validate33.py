"""Independent checks using the inherited full liquid and solid solver."""

from unittest.mock import patch
import numpy as np
from grammar33 import (
    SYS,
    FEED,
    network,
    read,
    save,
    pressure,
    highest,
    feed,
    residual,
    arrays,
    full,
)
from models31 import compare
from screen33 import panel, physical_grid
from phase31 import trace, EXACT, analyze


def finals():
    for q in read("folds"):
        if (q["method"], q["cut"]) in {
            ("trace", "S5"),
            ("tree_full", "S5"),
            ("leaf_full", "S5"),
            ("tree_full", "printed"),
        }:
            yield network([int(q[s]) for s in SYS], q["method"] + "_" + q["cut"])


def main():
    curves = []
    summary = []
    thermal = []
    ties = []
    scores = []
    paths = []
    models = list(finals())
    for s, faces in [("LNK", []), ("LNKC", range(3))] + [
        (s, [f]) for f, s in enumerate(SYS)
    ]:
        for x, t, a, c, parts in physical_grid(s, faces):
            for m in models:
                h = a + sum(parts[f][0][m.nodes[f]] for f in faces)
                cp = c + sum(parts[f][1][m.nodes[f]] for f in faces)
                v = np.linalg.eigvalsh(h)[:, 0]
                assert abs(h - h.swapaxes(-1, -2)).max() < 2.0e-5
                curves.extend(
                    [
                        [m.name, s, *full(y, s), t, u, w]
                        for y, u, w in zip(x, v, cp, strict=True)
                    ]
                )
    for m in models:
        c = m.crust("LNKC")
        scores.append(compare(m, [], ties, thermal))
        hot = highest(c.prepare(feed(0.1)), lo=550.0, scan=True)[0]
        p = pressure(c.model.build(FEED).partials(900.0)[0, -1])
        assert abs(hot - 729.5) <= 3 and 0.502 <= p <= 0.538
        with patch("phase31.change", residual):
            low, high, jump, heat, out = trace(
                m, EXACT, [*np.arange(630.0, 730.0, 5.0), 651.75, 725.15]
            )
        paths.extend([[m.name, t, *q] for t, q in out.items()])
        z = np.array([r[-2:] for r in curves if r[0] == m.name])
        assert z.shape == (736, 2) and z.min() > 0
        summary.append(
            [
                m.name,
                *m.nodes,
                p,
                hot,
                low,
                high,
                out[651.75][2],
                out[725.15][2],
                analyze(EXACT)[3] / out[725.15][2],
                len(z),
                *z.min(0),
            ]
        )
    save(
        "validation",
        "name n rms peak alt_n alt_rms alt_peak ties inv_rms inv_peak hot low kind host host_rms host_peak cp cp_rms cp_peak drive",
        scores,
    )
    save("curves", "name system L N K C T curvature Cp", curves)
    save("ties", "name system branch status kind T spill a b c d", ties)
    save("thermal", "name series n prediction observation rms peak", thermal)
    save(
        "network",
        "name LNC LKC NKC pressure hot10 onset hotINL mass651 mass725 Cs725 n min_eigen min_Cp",
        summary,
    )
    save(
        "paths",
        "name T solids mole mass L NL KN Li Na K Cs early remaining curvature balance spill",
        paths,
    )
    # Independent highest crossing on a 77-temperature grid for each selected rule.
    selected = {(q["system"], int(q["id"])) for q in read("held")}
    rows = read("predictions")
    checks = []
    for s, j in sorted(selected):
        f = SYS.index(s)
        x = arrays(panel(f))[0].reshape(-1, 3)
        c = network([j] * 3).crust(s)
        t = highest(c.prepare(x), lo=550.0, scan=True)[0]
        original = np.array(
            [
                [float(q[z]) for z in ("predicted", "corner1", "corner2")]
                for q in rows
                if q["system"] == s and int(q["id"]) == j
            ]
        ).ravel()
        delta = np.max(abs(original - t))
        assert delta < 2.0e-5
        checks.append([s, j, len(t), delta])
    save("scan", "system id points max_difference", checks)


def sections():
    rows = []
    fits = read("held")
    for f, s in enumerate(SYS):
        for label in sorted({r[0] for r in panel(f)}):
            points = [
                r
                for r in panel(f)
                if r[0] == label and r[2] == ("S5" if f == 0 else "printed")
            ]
            x = np.linspace(points[0][10:13], points[-1][10:13], 201)
            axis = np.linspace(points[0][4], points[-1][4], 201)
            for method in ("trace", "tree_local", "tree_full"):
                j = next(
                    int(q["id"])
                    for q in fits
                    if q["panel"] == label
                    and q["method"] == method
                    and q["cut"] == "S5"
                )
                c = network((j,) * 3).crust(s)
                ts, which, _, _ = highest(c.prepare(x), lo=550.0, scan=True)
                rows.extend(
                    [
                        [s, label, method, j, a, *y, t, c.phases[k]]
                        for a, y, t, k in zip(axis, x, ts, which, strict=True)
                    ]
                )
    save("sections", "system panel method id fraction a b c T primary", rows)


if __name__ == "__main__":
    main()
    sections()
