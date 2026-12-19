"""Matched scores for electronic response tests, with the same surfaces on all edges."""

from dataclasses import replace
import numpy as np
from base28 import save, read, metrics
from pathscores import MAIN, groups, controls4, four, screen, K4, host, phase
from electronic import correction
from plane28 import X, cost, stress, excess, T3, T4
from vapor28 import feed, U
from competition import highest
from portion28 import EXACT
from transfer28 import at_tie


def tests():
    yield "trace", MAIN
    yield "off", replace(MAIN, response="off")
    for a in ["liquid", "fixed", "ion"]:
        for b in ["soft", "bare"]:
            p = a + "_" + b + "_"
            for code in ["zero", "coupled", "F", "open", "coupled+zero"]:
                tag = p + code
                s = "old" if code == "zero" else "none"
                if code == "coupled+zero":
                    code = "coupled+" + p + "zero"
                yield tag, replace(MAIN, response="q:" + s + ":" + p + code)


CANDIDATES = dict(tests())


def detail():
    from grids28 import grid

    rows = []
    x0 = feed(U)
    for sys in K4:
        n = len(sys)
        x = grid(n, 60 if n == 3 else 35)
        for k in ["liquid", "fixed", "ion"]:
            for d in ["soft", "bare"]:
                for name in ("F", "coupled", "zero", "pair", "beyond", "open"):
                    code = f"{k}_{d}_{name}"
                    y, v, _ = correction(sys, code, x, False)
                    p = y[:, None] + v - (v * x).sum(axis=1, keepdims=True)
                    im = np.argmax(abs(y))
                    info = [""] * 3
                    if sys == "LNKC":
                        a, b, _ = correction(sys, code, x0, False)
                        info = [
                            correction(sys, code, X, False)[0],
                            a,
                            a + b[-1] - b @ x0,
                        ]
                    rows.append(
                        [
                            sys,
                            code,
                            len(x),
                            y.min(),
                            y.max(),
                            *x[im],
                            *([""] * (4 - n)),
                            p.min(),
                            p.max(),
                            *info,
                        ]
                    )
    save(
        "shell_range",
        "sys code n lo hi x1 x2 x3 x4 p_lo p_hi face at_pressure delta_mu",
        rows,
    )


def main():
    scores = []
    shape = []
    scenarios = []
    for name, q in tests():
        c = q.crust("LNKC")
        r = four(q, "kohler")[0]
        assert r[5] in ("ok", "peritectic")
        vals = groups(q, "kohler")
        b = {}
        for g, x, t, y, w in vals:
            b.setdefault(g, []).append((y - t) / w)
        v = np.concatenate(list(b.values()))
        grp = max(metrics(u)[0] for u in b.values())
        f = cost(c, T4)
        g = stress(c, T4 - 2.4, T3, 25000.0)
        inc = excess(c.model, T4 - 2.4, np.array([g[2]]))[1][0]
        data = []
        for k in K4:
            s = screen(q.crust(k))
            data.append(s)
            shape.append([name, k, *s])
        a = np.asarray(
            [[v if v != "" else np.nan for v in row] for row in data], dtype=float
        )
        t = highest(c.prepare(EXACT), lo=550.0, scan=True)[0]
        tie = at_tie(q.crust("LNK"), "primary")[1]
        scores.append(
            [
                name,
                c.model.count,
                *metrics(v)[::4],
                grp,
                v[-2],
                v[-1],
                tie["t"],
                *controls4(q),
                r[5],
                r[6],
                r[7],
                r[11],
                r[13],
                r[-3],
                r[-2],
                t,
                f[0],
                min(f[4]),
                g[3],
                inc,
                a[:, 6].min(),
                a[:, 12].min(),
                a[:, 5].min(),
                a[:, 2].sum(),
                a[:, 3].sum(),
                a[:, -3].sum(),
            ]
        )
        if name in (
            "trace",
            "off",
            "liquid_soft_zero",
            "liquid_soft_coupled",
            "liquid_soft_coupled+zero",
            "liquid_bare_coupled+zero",
        ):
            h = host(q)[0]
            u = phase(q)
            # See headers of path_grid.csv
            z = h[:, 8] == 1
            p = abs(u[:, -2] - 0.52) <= 0.018
            y = abs(u[:, -4] - 729.5) <= 3.0
            scenarios.append(
                [
                    name,
                    sum(z),
                    h[:, 1].max(),
                    sum(h[:, 2] > 1.5),
                    sum(p),
                    sum(y),
                    sum(p & y & z),
                    *[
                        v
                        for col in [u[:, 4], u[:, -4], u[:, -2]]
                        for v in (col.min(), col.max())
                    ],
                ]
            )
    save(
        "shell_scenarios",
        "model host_pass peak repeat P_pass hot_pass three_pass onset_min onset_max hot_min hot_max P_min P_max",
        scenarios,
    )
    save(
        "shell_scores",
        "model count host_rms host_max group_max assay_z fusion_z host_t LK_rms LK_max small_rms small_max panels_rms panels_max face_t status onset low_rms low_max hot P zP INL face gap need increment kmin exposed Cp_min missing multi reversed",
        scores,
    )
    header = next(iter(read("path_shape"))).keys()
    save("shell_shape", ["model", *list(header)[7:]], shape)


if __name__ == "__main__":
    main()
    detail()
