"""Independent phase scans, thermal checks and finite necessary inequalities."""

# ruff: noqa: E402
from dataclasses import replace
from unittest.mock import patch
import csv
import numpy as np
from network34 import (
    g,
    sc,
    bd,
    PRIOR,
    model,
    installed,
    read,
    save,
    STRUCTURES,
    nodes,
)
from phase31 import trace, EXACT, analyze
from models31 import compare
from select33 import metrics
from panels28 import value
import models31

EDGES = ("SP", "SP_axial_screen", "SP_opposed_screen", "zero_trans_screen")


def binary():
    with (PRIOR.parent / "statistical_network/results/binary.csv").open() as f:
        source = [
            r for r in csv.DictReader(f) if r["name"] == "fixed" and r["sys"] == "NC"
        ]
    with (PRIOR.parent / "entropy_transfer/inputs/markers.csv").open() as f:
        pixels = [
            r
            for r in csv.DictReader(f)
            if r["series"] == "L6" and r["event"] in ("upper", "square")
        ]
    rows = []
    scores = []
    for nc in EDGES:
        c = replace(g.MAIN, nc=nc).crust("NC")
        for key in ["upper", "square", "SP"]:
            data = [r for r in source if r["data"] == key]
            x = np.array([float(r["a"]) for r in data])
            y = np.array([float(r["T"]) for r in data])
            if key == "SP":
                xs = np.stack([x, x - 6 / 988, x + 6 / 988], 1)
                ys = np.stack([y, y - 6 * 400 / 544, y + 6 * 400 / 544], 1)
            else:
                pts = [q for q in pixels if q["event"] == key]
                xs = np.array([1 - value(q["px"], 236.5, 2101.5, 2.0) for q in pts])
                ys = np.array(
                    [800 + 500 * value(q["py"], 1321.5, 19.5, 2.0) for q in pts]
                )
            np.testing.assert_allclose(xs[:, 0], x)
            np.testing.assert_allclose(ys[:, 0], y)
            t, k, *_ = g.highest(
                c.prepare(np.column_stack([xs.ravel(), 1 - xs.ravel()])),
                lo=550.0,
                scan=True,
            )
            t = t.reshape(-1, 3)
            if nc == "SP":
                np.testing.assert_allclose(
                    t[:, 0], [float(r["prediction"]) for r in data], atol=1e-5
                )
            err = t[:, 0] - y
            out = np.maximum(0, np.maximum(t.min(1) - ys.max(1), ys.min(1) - t.max(1)))
            for i in range(len(x)):
                rows.append(
                    [nc, key, x[i], y[i], t[i, 0], err[i], out[i], c.phases[k[3 * i]]]
                )
            scores.append([nc, key, len(x), *metrics(err), *metrics(out)])
    save("binary", "edge source xNa T predicted error outside primary", rows)
    save("binary_scores", "edge source n rms peak outside_rms outside_peak", scores)


def bound():
    # One index fixes all three terms, so the upper bound also applies to
    # any fixed convex combination of these free energies.
    rows = []
    by_model = []
    good = [
        int(r["id"])
        for r in read("eligible")
        if r["mode"] == "physical" and int(r["pass"])
    ]
    for t, h in [(659.15, 661.2), (651.75, 671.2), (645.45, 666.2)]:
        a, b, c, d, s, u = bd.blocks(t, h)
        v = a + sum(
            mat[[nodes(j)[f] for j in range(len(STRUCTURES) + 1)]]
            for f, mat in enumerate([b, c, d])
        )
        for j in (0, 42, 113, 120):
            z = bd.vector(model(j).crust("LNKC").model, t, h, 732.5)
            np.testing.assert_allclose(v[j], np.r_[z, -z[-1]], atol=1e-7)
        for scope, ids in [("all", list(range(len(v)))), ("eligible", good)]:
            for n in (4, 6, 8):
                m = [v[ids], s, u]
                w = bd.separate(m, n)
                maxima = [(q @ w).max() for q in m]
                rows.append([t, h, scope, len(ids), n, sum(maxima), *w, *maxima])
        for j, z in enumerate(v):
            margins = z + s[:, None, :] + u[None, :, :]
            by_model.append(
                [t, h, j, *[margins[..., :n].min(2).max() for n in (4, 6, 8)]]
            )
    save(
        "bounds",
        "low high scope n constraints bound V Li K LC hotN hotK upperCs lowerCs liquid solid path",
        rows,
    )
    save("direct", "low high id four six eight", by_model)


def check_selected():
    rows = read("predictions")
    used = {(q["mode"], int(q["id"])) for q in read("folds")}
    checks = []
    for f, s in enumerate(g.SYS):
        x = g.arrays(sc.panel(f))[0].reshape(-1, 3)
        for k in sorted({nodes(j, mode)[f] for mode, j in used}):
            c = g.network((k,) * 3).crust(s)
            t = g.highest(c.prepare(x), lo=550.0, scan=True)[0]
            original = np.array(
                [
                    [float(q[z]) for z in ("predicted", "corner1", "corner2")]
                    for q in rows
                    if q["system"] == s and int(q["id"]) == k
                ]
            ).ravel()
            delta = np.max(abs(original - t))
            assert delta < 2e-5
            checks.append([s, k, len(t), delta])
    save("scan", "system node points max_difference", checks)


def validate():
    scores = []
    states = []
    thermal = []
    ties = []
    details = []
    paths = []
    curves = []
    panels = []
    chosen = sorted({int(q["id"]) for q in read("folds") if q["mode"] == "physical"})
    for nc in EDGES:
        background = replace(g.MAIN, nc=nc)
        # Inherited Crust and stability calls use the same altered binary.
        with (
            patch.object(models31, "MAIN", background),
            patch.object(sc, "MAIN", background),
        ):
            selected = chosen if nc == "SP" else [0, 42]
            for j in selected:
                q = replace(model(j), name=f"{nc}_{j}")
                assert q.crust("LNKC").model.count <= 10
                c = q.crust("LNKC")
                scores.append(compare(q, [], ties, thermal))
                hot = g.highest(c.prepare(g.feed(0.1)), lo=550.0, scan=True)[0]
                p = g.pressure(c.model.build(g.FEED).partials(900.0)[0, -1])
                with patch("phase31.change", g.residual):
                    low, high, jump, heat, out = trace(
                        q, EXACT, [*np.arange(630.0, 731.0, 5.0), 651.75, 725.15]
                    )
                paths.extend([[q.name, t, *z] for t, z in out.items()])
                curv = []
                cp = []
                for s, faces in [("LNK", []), ("LNKC", range(3))] + [
                    (s, [f]) for f, s in enumerate(g.SYS)
                ]:
                    for x, t, a, b, parts in sc.physical_grid(s, faces):
                        h = a + sum(parts[f][0][q.nodes[f]] for f in faces)
                        z = b + sum(parts[f][1][q.nodes[f]] for f in faces)
                        assert abs(h - h.swapaxes(-1, -2)).max() < 2.0e-5
                        val = np.linalg.eigvalsh(h)[:, 0]
                        curv.extend(val)
                        cp.extend(z)
                        states.append([q.name, s, t, len(z), val.min(), z.min()])
                assert len(curv) == 736
                details.append(
                    [
                        q.name,
                        p,
                        hot,
                        low,
                        high,
                        out[651.75][2],
                        analyze(EXACT)[3] / out[725.15][2],
                        min(curv),
                        min(cp),
                        int(
                            0.502 <= p <= 0.538
                            and abs(hot - 729.5) <= 3
                            and min(curv) > 0
                            and min(cp) > 0
                        ),
                    ]
                )
                for f, s in enumerate(g.SYS):
                    src = [
                        r
                        for r in sc.panel(f)
                        if r[2] == ("S5" if f == 0 else "printed")
                    ]
                    for k in sorted({r[0] for r in src}):
                        z = [r for r in src if r[0] == k]
                        x, y, _ = g.arrays(z)
                        c = q.crust(s)
                        t, branch, *_ = g.highest(
                            c.prepare(x[:, 0]), lo=550.0, scan=True
                        )
                        for i, r in enumerate(z):
                            drive = c.prepare(x[i, 0])(float(y[i, 0]))
                            panels.append(
                                [
                                    q.name,
                                    s,
                                    k,
                                    r[4],
                                    *x[i, 0],
                                    y[i, 0],
                                    t[i],
                                    t[i] - y[i, 0],
                                    c.phases[branch[i]],
                                    c.phases[drive.argmax()],
                                    drive.max(),
                                ]
                            )
                        if nc == "SP" and j in (0, 42) or (s == "NKC" and j == 0):
                            grid = np.linspace(x[0, 0], x[-1, 0], 151)
                            temps, which, *_ = g.highest(
                                c.prepare(grid), lo=550.0, scan=True
                            )
                            curves.extend(
                                [
                                    [q.name, k, coord, *a, t, c.phases[w]]
                                    for coord, a, t, w in zip(
                                        np.linspace(z[0][4], z[-1][4], 151),
                                        grid,
                                        temps,
                                        which,
                                        strict=True,
                                    )
                                ]
                            )
    save(
        "validation",
        "name n rms peak alt_n alt_rms alt_peak ties inv_rms inv_peak hot low kind host host_rms host_peak cp cp_rms cp_peak drive",
        scores,
    )
    save("states", "name system T n min_eigen min_Cp", states)
    save("ties", "name system branch status kind T spill a b c d", ties)
    save("thermal", "name series n prediction observation rms peak", thermal)
    save(
        "network",
        "name pressure hot10 onset hotINL mass651 Cs725 min_eigen min_Cp pass",
        details,
    )
    save(
        "paths",
        "name T solids mole mass L NL KN Li Na K Cs early remaining curvature balance spill",
        paths,
    )
    save(
        "panels",
        "name system panel fraction a b c T predicted error primary primary_at_marker drive_at_marker",
        panels,
    )
    save("sections", "name panel fraction a b c T primary", curves)


if __name__ == "__main__":
    with installed():
        binary()
        bound()
        validate()
        check_selected()
