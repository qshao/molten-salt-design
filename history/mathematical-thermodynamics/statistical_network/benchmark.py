"""Matched comparisons, event identities, and stability."""

import numpy as np
from dataclasses import replace
from base29 import save, prior, metrics, R
from nodes29 import NETS
from controls29 import REFS, Reference
from pathscores import groups, K4, PANELS, screen, score_at, at_tie
from isolated28 import controls
from transfer28 import START
from panels28 import arrays, evaluate
from vapor28 import T, U, feed, pure
from portion28 import EXACT
from quaternary import lever
from competition import highest, inv
from controls28 import two

ALL = REFS | NETS
DIXON = {
    "D6_38a": 726.9,
    "D6_38b": 740.2,
    "D7_55a": 653.9,
    "D7_55b": 671.1,
    "D8_56": 841.4,
    "D8_58": 841.4,
    "D8_57": 841.4,
}
BRANCH = dict(
    zip(DIXON, ["heavy", "light", "light", "heavy", "primary", "primary", "primary"])
)


def pressure(c):
    mu = c.model.build(feed(U)).partials(T)[0, -1]
    a, b = pure(T)
    z = U * np.exp(mu / (R * T))
    return mu, a * z + 2 * b * z * z


def rmsmax(v):
    return metrics(v)[::4]


def run():
    summary = []
    obs = []
    panels = []
    ties = []
    matches = []
    edge = []
    shape = []
    thermal = []
    detail = []
    event = [
        float(r["T"])
        for r in prior.read("dixon", prior.IN)
        if r["table"] == "S6" and r["mode"] == "heat" and r["event"] == "LiCsF2 MP"
    ]
    stats = []
    for name, q in ALL.items():
        print(name, flush=True)
        c = q.crust("LNKC")
        if name != "SP":
            assert c.model.count <= 10
        pressure_mu, p = pressure(c)
        blocks = {}
        heat = []
        cp = []
        for a, x, y, h, w in groups(q, "kohler"):
            z = (h - y) / w
            thermal.append([name, a, x, y, h, w, z])
            blocks.setdefault(a, []).append(z)
            if a.startswith("H"):
                heat.append(h - y)
            if a == "Cp":
                cp.append(h - y)
        allz = np.concatenate(list(blocks.values()))
        v = np.sort(abs(allz))
        largest = max(rmsmax(j)[0] for j in blocks.values())
        stats.append(
            [
                name,
                *rmsmax(heat),
                *rmsmax(cp),
                thermal[-2][4],
                thermal[-1][4],
                *rmsmax(allz),
                largest,
                v[-2],
                int(largest <= 1 and v[-1] <= 2 and v[-2] <= 1.5),
            ]
        )
        for k, n, x, y in controls():
            b = q.crust(k)
            u, i, _, _ = highest(b.prepare(two(x)), lo=550.0, scan=True)
            edge.extend(
                [name, k, n, a, d, f, f - d, b.phases[j]]
                for a, d, f, j in zip(x, y, u, i, strict=True)
            )
            detail.append([name, k, n, len(x), *rmsmax(u - y)])
        compact = []
        panel = []
        printed = []
        pix = []
        inv_errors = []
        ok = True
        for k in K4:
            b = q.crust(k)
            invs = {}
            for br, *_ in START[k]:
                lab, e, status = at_tie(b, br)
                ties.append(
                    [
                        name,
                        k,
                        br,
                        status,
                        " ".join(lab),
                        *(
                            [
                                e["kind"],
                                e["t"],
                                e["spill"],
                                *e["x"],
                                *[""] * (4 - len(k)),
                            ]
                            if e
                            else [""] * 7
                        ),
                    ]
                )
                if status == "ok":
                    invs[br] = e
            if k == "LNKC":
                continue
            for row, x, y, d, ph, *_ in score_at(b):
                label = row["source"]
                if row["event"] == "cooling":
                    continue
                obs.append([name, k, label, *x, y, y + d, d, ph])
                compact.append(d)
                if label in DIXON:
                    e = invs.get(BRANCH[label])
                    good = e is not None and e["kind"] == row["event"]
                    u = e["t"] if good else np.nan
                    matches.append(
                        [
                            name,
                            k,
                            label,
                            row["event"],
                            y,
                            DIXON[label],
                            DIXON[label] - y,
                            u,
                            u - y,
                            good,
                        ]
                    )
                    if good:
                        inv_errors.append(u - y)
                    else:
                        ok = False
            if k == "LNK":
                continue
            for cut in ("S5", "printed") if k == "LNC" else ("printed",):
                rows = [
                    r for r in PANELS if r[1] == k and r[3] == "upper" and r[2] == cut
                ]
                x, y, lab = arrays(rows)
                t, ph, z, w = evaluate(b, x, y, lab)
                detail.append([name, k, cut, len(z), *rmsmax(z)])
                if cut == "printed":
                    printed.extend(z)
                if k != "LNC" or cut == "S5":
                    panel.extend(z)
                    pix.extend(w)
                for i in range(len(z)):
                    panels.append(
                        [
                            name,
                            k,
                            lab[i, 0],
                            cut,
                            *x[i, 0],
                            y[i, 0],
                            t[i, 0],
                            z[i],
                            ph[i],
                            w[i],
                        ]
                    )
        assert len(panel) == len(printed) == 70 and len(compact) == 10
        status, tie, a = lever(c, feed(np.array([0.01, 0.03, 0.05, 0.10])))
        assert status == "ok"
        low = tie["t"]
        hot = highest(
            c.prepare(np.stack([EXACT, feed(0.05), feed(0.1)])), lo=550.0, scan=True
        )[0]
        summary.append(
            [
                name,
                c.model.count,
                *rmsmax(compact),
                *rmsmax(panel),
                sum(abs(np.array(panel)) > 50),
                *rmsmax(printed),
                *rmsmax(pix),
                len(inv_errors),
                *(rmsmax(inv_errors) if ok else ("", "")),
                pressure_mu,
                p,
                low,
                *rmsmax(low - np.array(event)),
                *hot,
                a[1][-1],
                a[2][-1],
            ]
        )
    for name, q in {**ALL, "D9": Reference("D9")}.items():
        for ref in ["SP", "D"]:
            b = replace(q.crust("KC"), ref=ref)
            e = inv(b, b.phases, [0.43, 0.57], 902)
            sol = e["solids"][1, 0]
            xy = np.array([0.32, 0.15])
            vals = highest(b.prepare(two(xy)), lo=550.0, scan=True)[0]
            shape.append(
                [
                    name,
                    ref,
                    e["x"][1],
                    sol,
                    e["t"],
                    e["t"] - 898.0,
                    e["t"] - 904.3,
                    *vals,
                    *rmsmax(vals - [928.5, 950.2]),
                ]
            )
    save("heats", "name group xLi measured calculated scale residual_scaled", thermal)
    save(
        "thermal",
        "name H_rms H_peak Cp_rms Cp_peak assay fusion scaled_rms scaled_peak group_max second pass",
        stats,
    )
    save("binary", "name sys data a T prediction error phase", edge)
    save("contacts", "name sys source a b c T prediction error phase", obs)
    save(
        "panels",
        "name sys panel cut a b c T prediction error phase pixel_residual",
        panels,
    )
    save("by_source", "name sys data n rms peak", detail)
    save("ties", "name sys branch status solids type T spill a b c d", ties)
    save(
        "matched",
        "name sys source event T Dixon Dixon_err model model_err valid",
        matches,
    )
    save(
        "KC",
        "name ref xCs xK_solid T error_898 error_904 T32 T15 S4_rms S4_peak",
        shape,
    )
    save(
        "score",
        "name n contacts_rms contacts_peak panels_rms panels_peak over50 printed_rms printed_peak pixel_rms pixel_peak valid ties_rms ties_peak mu pressure onset S6_rms S6_peak T_wt T05 T10 fraction10 lost10",
        summary,
    )


def grids():
    checks = []
    for name, q in ALL.items():
        print("grid", name, flush=True)
        for k in K4:
            s = screen(q.crust(k))
            checks.append([name, k, *s])
            save("shape", list(prior.read("network_shape")[0]), checks)


if __name__ == "__main__":
    run()
    grids()
