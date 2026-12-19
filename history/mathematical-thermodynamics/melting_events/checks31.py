"""Matched comparisons and physical checks. No calibration to cooling samples."""

import numpy as np
import csv
from models31 import ALL, HERE, change, save, full, R
from phase31 import EXAMPLES, EXACT, MM, ELEMENT, analyze, samples, errors
from stability30 import mesh


def data(name):
    with open(HERE / "results" / (name + ".csv")) as f:
        return list(csv.DictReader(f))


def curves():
    out = []
    for name in EXAMPLES:
        print(name, flush=True)
        m = ALL[name]
        for sys, x in mesh():
            k = ["LNKC".index(i) for i in sys]
            c = m.crust(sys)
            for t in [659.15, 732.5, 900.0, 1150.0]:
                cp = x @ c.model.cp(c.ref) + c.model.build(x).bulk(t)[2]

                def mu(y):
                    return (
                        c.model.m.build(y).partials(t)[0]
                        + change(m, full(y, sys), t)[1][k]
                    )

                step = 1.0e-5
                d = np.eye(len(x))[:-1] - np.eye(len(x))[-1]
                h = (
                    np.array(
                        [(mu(x + step * z) - mu(x - step * z)) / (2 * step) for z in d]
                    )
                    @ d.T
                )
                w = np.linalg.inv(np.linalg.cholesky(R * t * (d / x) @ d.T))
                eig = np.linalg.eigvalsh(w @ ((h + h.T) / 2) @ w.T)[0] + 1
                out.append(
                    [
                        name,
                        sys,
                        *full(x, sys),
                        t,
                        eig,
                        cp,
                        abs(w @ (h - h.T) @ w.T).max(),
                    ]
                )
    save("curves", "model sys L N K C T eigen Cp skew", out)
    rows = []
    for k in EXAMPLES:
        a = np.array([r[-3:] for r in out if r[0] == k])
        rows.append(
            [
                k,
                len(a),
                a[:, 0].min(),
                (a[:, 0] <= 0).sum(),
                a[:, 1].min(),
                a[:, 1].max(),
                a[:, 2].max(),
            ]
        )
    save("shape", "model n min_eigen unstable min_Cp max_Cp max_skew", rows)


def cooling():
    a = samples()
    t = np.array(list(a))
    val, width = np.stack(list(a.values()), axis=1)
    fs = np.loadtxt(HERE / "inputs/factsage.csv", delimiter=",", skiprows=1)
    fs[:, 0] += 273.15
    feed = analyze(EXACT)
    rows = []
    for temp, z, b in zip(t, val, width):
        rows.append(
            [
                temp,
                z @ (MM / ELEMENT),
                z[3],
                b[3],
                feed[3] / z[3],
                1 - feed[3] / (z[3] - b[3]),
                1 - (val[-1, 3] + width[-1, 3]) / (z[3] - b[3]),
                z[3] / val[-1, 3],
                (z[3] - b[3]) / (val[-1, 3] + width[-1, 3]),
            ]
        )
    save(
        "balance",
        "T implied_total Cs bar mass_if_all_Cs min_solid_nominal min_solid_hot_reference relative relative_lower",
        rows,
    )
    pred = np.column_stack([np.interp(t, fs[:, 0], v) for v in fs[:, 1:].T])
    # The final 477 C observation is above the published liquidus.
    pred[-1] = feed
    fs_rows = []
    for u, z, b, v in zip(t, val, width, pred):
        for i, el in enumerate(["Li", "Na", "K", "Cs"]):
            fs_rows.append([u, el, z[i], b[i], v[i], v[i] - z[i], (v[i] - z[i]) / b[i]])
    save("factsage", "T element measured bar predicted residual scaled", fs_rows)
    r = data("liquid")
    metrics = []
    for name in EXAMPLES + ["FactSage"]:
        if name == "FactSage":
            p = pred[:, 3]
        else:
            p = np.array(
                [
                    float(x["predicted"])
                    for x in r
                    if x["model"] == name and x["element"] == "Cs"
                ]
            )
        z = val[:, 3]
        b = width[:, 3]
        diff = p - z
        # Compare relative trends normalized to the same hottest sample.
        q = p[:-1] / p[-1]
        lo = (z[:-1] - b[:-1]) / (z[-1] + b[-1])
        hi = (z[:-1] + b[:-1]) / (z[-1] - b[-1])
        metrics.append(
            [
                name,
                *errors(diff),
                *errors(diff / b),
                int((abs(diff) <= b).sum()),
                *errors(q - z[:-1] / z[-1]),
                int(((q >= lo) & (q <= hi)).sum()),
            ]
        )
    save(
        "Cs",
        "model rms peak scaled_rms scaled_peak inside relative_rms relative_peak relative_inside",
        metrics,
    )
    # Inverse readings only on the strictly decreasing, enriched branch.
    # First four points are above the fully liquid reference even at both bar extremes.
    intervals = []
    for name in ["trace", "combined_3", "combined_3_cn", "FactSage"]:
        if name == "FactSage":
            table = fs[fs[:, 0] <= 743.2][:, [0, 4]]
        else:
            table = np.array(
                [
                    [float(q["T"]), feed[3] / float(q["mass"])]
                    for q in data("path")
                    if q["model"] == name
                    and q["batch"] == "INL"
                    and float(q["mass"]) < 1
                ]
            )
        assert (np.diff(table[:, 1]) < 0).all()
        for u, b, z in zip(t[:4], width[:4, 3], val[:4, 3]):
            low, high = np.array([z - b, z + b])
            assert table[-1, 1] < low and table[0, 1] > high
            # Endpoints are bracketed by actual vertices. No extrapolation or tuning.
            i = np.flatnonzero(table[:, 1] >= high)[-1]
            j = np.flatnonzero(table[:, 1] <= low)[0]
            a1, a2 = np.interp([high, low], table[::-1, 1], table[::-1, 0])
            intervals.append(
                [name, u, table[i, 0] - u, table[j, 0] - u, a1 - u, a2 - u]
            )
    save(
        "offset",
        "model T lower_bracket upper_bracket interpolated_low interpolated_high",
        intervals,
    )


if __name__ == "__main__":
    cooling()
    curves()
