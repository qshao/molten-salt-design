"""Composition, temperature and data protocol checks, independent of model selection."""

from itertools import combinations
from collections import defaultdict
import numpy as np
from ladder35 import ANIONS, PURE, CODE, read, save, salts
from liquid36 import evaluate
from solids36 import point, metrics
from search36 import finalists


def key(law):
    return law if isinstance(law, str) else law.key


def weighted_slope(t, h, w):
    t, h, w = map(np.asarray, (t, h, w))
    u = t - w @ t / w.sum()
    return (w * u) @ (h - w @ h / w.sum()) / ((w * u) @ u)


def cpbase(s, a):
    return np.array([float(PURE[z]["Cp1300"]) for z in salts(s, a)])


def droptests(laws):
    data = read("beilmann", "inputs")
    rows = []
    sums = []
    detail = []
    for law in laws:
        errors = defaultdict(list)
        for q in read("printed_slopes", "inputs"):
            if q["j"] == "3" or float(q["xLi"]) == 0:
                continue
            s = "LK" if q["j"] == "2" else "LC"
            u, y, w = map(float, (q["xLi"], q["Cp"], q["scale"]))
            x = np.array([u, 1 - u])
            t, h, sd, n = np.array(
                [
                    [float(r[k]) for k in ["T", "H", "sd", "n"]]
                    for r in data
                    if r["j"] == q["j"] and float(r["xLi"]) == u
                ]
            ).T
            hmix = np.array([evaluate(s, "F", x, T, law)[2] for T in t])
            predicted = t * (x @ cpbase(s, "F")) + hmix
            for method, weight in [
                ("printed_sd", 1 / sd**2),
                ("sem", n / sd**2),
                ("equal", np.ones(len(t))),
            ]:
                hobs = weighted_slope(t, h, weight)
                hp = weighted_slope(t, predicted, weight)
                d = hp - y
                # Only compare with the reported slope and width under the same operator.
                rows.append(
                    [
                        law.key,
                        s,
                        u,
                        method,
                        len(t),
                        sum(n),
                        y,
                        w,
                        hobs,
                        hp,
                        hp - hobs,
                        d if method == "printed_sd" else None,
                        d / w if method == "printed_sd" else None,
                    ]
                )
                if method == "printed_sd":
                    errors[s].append((d, d / w))
                    residual = predicted - h
                    residual -= np.average(residual, weights=weight)
                    for v in zip(t, n, h, sd, hmix, residual):
                        detail.append([law.key, s, u, *v, v[-1] / v[3]])
        for s in ["LK", "LC", "all"]:
            vec = errors["LC"] + errors["LK"] if s == "all" else errors[s]
            d, z = np.array(vec).T
            sums.append(
                [law.key, s, len(d), *metrics(d), *metrics(z), np.sum(abs(z) <= 1)]
            )
    save(
        "slopes",
        "law system xLi method points drops reported width observed predicted delta_recalc delta_report scaled",
        rows,
    )
    save(
        "slope_scores", "law system count rms peak scaled_rms scaled_peak inside", sums
    )
    save("drop_shapes", "law system xLi T n H sd Hmix centered_error scaled", detail)


def transfer(laws):
    rows = []
    sums = []
    for law in ["trace", "SP", *laws]:
        errors = defaultdict(list)
        for i, q in enumerate(read("fluoride_phase", "inputs")):
            s, g = q["sys"], q["group"]
            u, T = float(q["a"]), float(q["T"])
            if law == "trace":
                p, solid = float(q["pred"]), q["phase"]
            else:
                p, solid, _ = point(s, "F", np.array([u, 1 - u]), law)
            err = p - T
            scale = 2.5 if g == "thesis" else None
            rows.append(
                [
                    key(law),
                    s,
                    g,
                    i,
                    u,
                    T,
                    p,
                    err,
                    solid,
                    scale,
                    err / scale if scale else None,
                ]
            )
            for k in [(s, g), (s, "all"), ("all", "all")]:
                errors[k].append(err)
        for (s, g), e in errors.items():
            sums.append([key(law), s, g, len(e), *metrics(e), np.mean(e)])
    save(
        "fluoride_markers",
        "law system dataset i x_first T calc error crystal width scaled",
        rows,
    )
    save("fluoride_scores", "law system dataset n rms peak bias", sums)


def updatedheat(laws):
    rows = []
    sums = []
    for law in laws:
        errs = defaultdict(list)
        for q in read("observations", "inputs"):
            u, t, h, w = [float(q[k]) for k in ("x", "T", "H", "width")]
            y = evaluate("LK", "F", [u, 1 - u], t, law)[2]
            rows.append([law.key, t, u, h, w, y, y - h, (y - h) / w])
            for label in (str(int(t)), "all"):
                errs[label].append([y - h, (y - h) / w, w])
        for label, vec in errs.items():
            e, z, w = np.array(vec).T
            sums.append(
                [
                    law.key,
                    label,
                    len(e),
                    *metrics(e),
                    *metrics(z),
                    (np.abs(z) <= 1).sum(),
                    *metrics(np.maximum(0, abs(e) - w)),
                ]
            )
    save("updated_heat", "law T xLi H width calc error scaled", rows)
    save(
        "updated_scores",
        "law T n rms peak scaled_rms scaled_peak inside beyond_rms beyond_peak",
        sums,
    )


def interiors(k, n):
    for cuts in combinations(range(1, n), k - 1):
        yield np.diff([0, *cuts, n]) / n


def support(k, order):
    yield np.full(k, 1 / k)
    if k > 1:
        yield from interiors(k, order)
        for i in range(k):
            x = np.full(k, 1e-5)
            x[i] = 1 - (k - 1) * 1e-5
            yield x


def survey(law, order=8, step=100):
    rows = []
    witness = []
    for a in ANIONS:
        for k in range(1, 5):
            for ids in combinations(CODE, k):
                s = "".join(ids)
                ref = cpbase(s, a)
                minima = {}
                negative = np.zeros(3, int)
                num = 0
                balance = 0
                for x in support(k, order):
                    for t in range(500, 1501, step):
                        mu, g, h, c, m, p, conf, cv = evaluate(s, a, x, t, law)
                        balance = max(balance, np.max(abs(m.sum(axis=1) - x)))
                        vals = [cv if k > 1 else np.inf, conf, x @ ref + c]
                        negative += np.array(vals) < 0
                        num += 1
                        for idx, v in enumerate(vals):
                            if idx == 0 and k == 1:
                                continue
                            if idx not in minima or v < minima[idx][0]:
                                minima[idx] = (v, t, "/".join(f"{q:.8g}" for q in x))
                rows.append(
                    [
                        law.key,
                        s,
                        a,
                        num,
                        balance,
                        *[minima.get(i, [None])[0] for i in range(3)],
                        *negative,
                    ]
                )
                for idx, record in minima.items():
                    witness.append(
                        [law.key, s, a, ["curve", "entropy", "capacity"][idx], *record]
                    )
    return rows, witness


def scan(laws):
    rows = []
    witness = []
    for law in laws:
        summary, samples = survey(law)
        rows.extend(summary)
        witness.extend(samples)
    save(
        "stability",
        "law system anion samples balance curvature Sconf_R Cp minuses_curvature minuses_entropy minuses_Cp",
        rows,
    )
    save("stability_witness", "law system anion quantity value T fractions", witness)


if __name__ == "__main__":
    laws = finalists()
    droptests(laws)
    transfer(laws)
    updatedheat(laws)
    scan(laws)
