"""Comparisons using the reported temperature operators and units."""

import numpy as np
from base27 import save, PARENT, CENTRAL, PARAMS, CENTER, LK
from phase import markers, edge, NOMINAL, ASSAY, BINARIES, EDGE, MASS
from motif_check import CALVET, fields, line
from cages import GATES, corrected, result
from population import PURE_CP
from thermal_motif import term
from tail import grades


def archive(name):
    return np.genfromtxt(
        PARENT / "inputs" / (name + ".csv"), delimiter=",", skip_header=1
    )


def series():
    t, s2, s3 = archive("anl2020").T
    for name, y in [("ANL20_S2", s2), ("ANL20_S3", s3)]:
        yield name, t + 273.15, t + 273.15, y, np.nan * y
    t = np.arange(500, 701, 50) + 273.15
    yield (
        "ANL21",
        t,
        t,
        np.array([1.63, 1.64, 1.65, 1.64, 1.66]),
        np.array([0.008, 0.008, 0.008, 0.005, 0.005]),
    )
    for name, (t, y) in zip(["20", "10", "5"], np.split(archive("rudenko").T, 3)):
        yield "Rud" + name, t, t, y, 0.10 * y
    t, dt, y = CALVET.T
    yield "Calvet", t, t + dt, y, np.nan * y
    _, t, b, *runs, y = archive("li2025").T
    yield "sim_Li", t, b, y, np.std(runs, axis=0, ddof=1)


def specific(x, a, b, m, kind):
    if np.all(a == b):
        c = np.array([corrected(x, t, m)[1] for t in a]) + term(x, a, kind)[3]
    else:
        c = (fields(x, b, kind, CENTRAL, m)[0] - fields(x, a, kind, CENTRAL, m)[0]) / (
            b - a
        )
    return (c + x @ PURE_CP) / (x @ MASS)


def aggregate():
    panel = []
    raw = []
    controls = []
    phase = []
    ps = []
    for key in ("fixed", "add", "trace", "dipole"):
        m = GATES[key]
        for e, (x, y), pair in zip(EDGE, markers(), BINARIES):
            v = line(edge(x, pair), "flat", PARAMS, m) - y
            s = grades(v)
            phase.append(
                [
                    key,
                    e,
                    len(x),
                    *s[CENTER, :3],
                    s[:, 1].max(),
                    np.max(np.ptp(v, axis=0)),
                ]
            )
            ps.extend([[key, e, a, b, c + b, c] for a, b, c in zip(x, y, v[CENTER])])
        for kind in ("flat", "triangle", "ring"):
            for basis, x in [("nominal", NOMINAL), ("approx_assay", ASSAY)]:
                for sample, a, b, y, u in series():
                    p = specific(x, a, b, m, kind)
                    error = p - y
                    scale = error / u
                    temp = line(x, kind, CENTRAL, m)
                    raw.extend(
                        [
                            [key, kind, basis, sample, *v]
                            for v in zip(a, b, y, u, p, error, scale, a < temp)
                        ]
                    )
                    panel.append(
                        [
                            key,
                            kind,
                            basis,
                            sample,
                            len(a),
                            np.mean(p),
                            np.mean(y),
                            np.mean(error),
                            *grades(error[None, :])[0, :3],
                            max(abs(scale)),
                            sum(abs(error) > y * 0.05),
                            sum(abs(error) > y * 0.10),
                            sum(a < temp),
                        ]
                    )
    for key in ("fixed", "add", "trace", "dipole"):
        for x in (0.0971, 0.09848728677180563, 0.185, 0.25, 0.5229):
            a = edge(x, LK)
            m = GATES[key]
            z = line(a, "flat", PARAMS, m).ravel()
            t = [1121.0, 1176.0, 1360.0]
            h = np.array([result(a, u, m, PARAMS)[0].ravel() for u in t])
            delta = np.diff(h, axis=0) / np.diff(t)[:, None]
            for i, v in enumerate(delta):
                controls.append(
                    [
                        key,
                        x,
                        t[i],
                        t[i + 1],
                        z.min(),
                        z[CENTER],
                        z.max(),
                        v.min(),
                        v[CENTER],
                        v.max(),
                        a @ PURE_CP,
                    ]
                )
    save(
        "secondary_Cp",
        "gate motif basis set n prediction observation bias rms max top3 max_scaled over5pct over10pct below_liquidus",
        panel,
    )
    save(
        "secondary_points",
        "gate motif basis set Ta Tb y scale prediction error scaled below_liquidus",
        raw,
    )
    save("other_edges", "gate edge n rms max top3 grid_max grid_range", phase)
    save("other_markers", "gate edge x T prediction error", ps)
    save(
        "low_li",
        "gate xLi Ta Tb liquidus_min liquidus liquidus_max min central max ideal",
        controls,
    )


if __name__ == "__main__":
    aggregate()
