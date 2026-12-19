"""Common evaluations. Every modified binary is solved from scratch."""

from pathlib import Path
import sys
import numpy as np
from itertools import combinations
from functools import lru_cache
from multiprocessing import Pool

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cycle6"))
import tree as tr
from lab import (
    DATA,
    IDS,
    Model,
    ORDER,
    R,
    ps,
    shapes,
    auxiliary,
    save,
    read,
    CORE,
    tangent,
)
from context42 import tables, compare, scores
from surfaces import Derivative, term, local_pairs, decompose, select
from validate import check
from face_exchange import series, predict, lookup, panel_scores
from folds import errors, cv
from grouped import all_metrics, groups
from scipy.optimize import brentq


class Canonical:
    def state(self, s, a, x, t):
        x = np.asarray(x, float)
        if s == "".join(sorted(s, key=ORDER.index)):
            return self.calc(s, a, x, t)
        v = np.argsort([ORDER.index(i) for i in s])
        w = np.argsort(v)
        z = self.calc("".join(s[i] for i in v), a, x[v], t)
        return Derivative(z.g, z.v[w], z.h[np.ix_(w, w)], z.enthalpy, z.cp)

    def __call__(self, s, a, x, t):
        return self.state(s, a, x, t).mu(x) + R * t * np.log(x)


def one(item):
    name, m = item
    res = []
    for i, s, a, x, t in series():
        if hasattr(m, "affected") and not m.affected(s, a):
            continue
        try:
            r = predict(m, s, a, x, t)
        except (ValueError, RuntimeError) as ex:
            r = {"fail": str(ex)}
        res.append(
            dict(id=i, system=s + "-" + a, n_cations=len(s), T_K=t, model=name, **r)
        )
    return res


def evaluate(models, out):
    with Pool(3) as pool:
        records = pool.map(one, models.items())
    fails = [r for g in records for r in g if "fail" in r]
    if fails:
        save(out / "failed.csv", fails)
    invalid = {f["model"] for f in fails}
    allrows = []
    ss = []
    tab = []
    delta = []
    baseline = {r["id"]: r for r in records[0]}
    assert len(baseline) == 396 and next(iter(models)) == "study38"
    for (name, m), g in zip(models.items(), records):
        if name in invalid:
            continue
        rows = {i: dict(r, model=name) for i, r in baseline.items()}
        rows.update({r["id"]: r for r in g})
        for i, r in rows.items():
            b = baseline[i]
            r.update(
                delta_K=r["predicted_K"] - b["predicted_K"],
                delta_drive=r["drive"] - b["drive"],
                change_phase=int(r["phase"] != b["phase"]),
            )
        allrows.extend(rows.values())
    ref = lookup(allrows)
    for name, m in models.items():
        if name in invalid:
            continue
        for label, ids in [
            ("full", IDS),
            ("binary", [i for i in IDS if len(DATA[i].s) == 2]),
            ("higher", [i for i in IDS if len(DATA[i].s) > 2]),
            ("ternary", [i for i in IDS if len(DATA[i].s) == 3]),
            ("four", [i for i in IDS if len(DATA[i].s) == 4]),
        ]:
            ss.append(panel_scores(ref, name, ids, label))
        for i, s, a, x, t, width, src, mode, table, orig in tables():
            tab.append(
                dict(
                    **ref[i, name],
                    width_K=width,
                    family=src,
                    mode=mode,
                    original=orig,
                    table=table,
                )
            )
        if hasattr(m, "affected"):
            for label in ["binary", "higher"]:
                ids = [
                    i
                    for i in IDS
                    if (len(DATA[i].s) == 2) == (label == "binary")
                    and m.affected(DATA[i].s, DATA[i].a)
                ]
                if ids:
                    delta.append(panel_scores(ref, name, ids, label))
    save(out / "temperatures.csv", allrows)
    save(out / "scores.csv", ss)
    save(out / "numerical.csv", compare(tab))
    if delta:
        save(out / "affected.csv", delta)
    thermal = []
    for name, m in models.items():
        for r in auxiliary.thermal_data(m, name):
            r.pop("unused", None)
            thermal.append(r)
    save(out / "thermal.csv", thermal)
    for r in ss:
        if r["panel"] == "full":
            print(
                r["model"],
                *[
                    round(r[k], 3)
                    for k in (
                        "rms_K",
                        "equal_system_rms_K",
                        "peak_K",
                        "below10",
                        "above40",
                        "severe_new",
                        "min_curvature",
                    )
                ],
                flush=True,
            )
    print("unbracketed", invalid, flush=True)
    return invalid


def test(models, out):
    checks = []
    rows = []
    for name, m in models.items():
        if name in ps.controls():
            continue
        rng = np.random.default_rng(7189)
        for a in ["F", "Cl"]:
            vals = []
            faces = []
            perms = []
            for n in range(2, 6):
                for s in map("".join, combinations(ORDER, n)):
                    if hasattr(m, "affected") and not m.affected(s, a):
                        continue
                    for t in (450.0, 750.0, 1100.0, 1500.0):
                        for x in [
                            np.ones(n) / n,
                            rng.dirichlet(np.full(n, 0.4)),
                            rng.dirichlet(np.full(n, 3.0)),
                        ]:
                            z = m.state(s, a, x, t)
                            U = tangent(x)
                            vals.append(
                                (
                                    1 + np.linalg.eigvalsh(U.T @ z.h @ U)[0] / (R * t),
                                    s,
                                    t,
                                    " ".join(map(str, x)),
                                )
                            )
                        if t in (750.0, 1100.0):
                            checks.append(check(len(checks), s, a, x, t, name, m, rng))
                        if t == 750.0:
                            perms.append(
                                max(
                                    abs(
                                        z.mu(x)
                                        - m.state(s[::-1], a, x[::-1], t).mu(x[::-1])[
                                            ::-1
                                        ]
                                    )
                                )
                            )
                            for j in range(n):
                                xx = np.delete(x, j)
                                xx /= xx.sum()
                                y = np.insert(xx * (1 - 1e-10), j, 1e-10)
                                target = (
                                    m.state(s[:j] + s[j + 1 :], a, xx, t).mu(xx)
                                    if n > 2
                                    else np.zeros(1)
                                )
                                faces.append(
                                    max(
                                        abs(
                                            np.delete(m.state(s, a, y, t).mu(y), j)
                                            - target
                                        )
                                    )
                                )
            if not vals:
                continue
            low, s, t, x = min(vals)
            rows.append(
                dict(
                    model=name,
                    a=a,
                    n=len(vals),
                    negative=sum(u[0] <= 0 for u in vals),
                    lowest=low,
                    system=s,
                    T=t,
                    x=x,
                    face_Jmol=max(faces),
                    permutation_Jmol=max(perms),
                )
            )
            assert max(faces) < 0.005 and max(perms) < 1e-6, (
                name,
                a,
                max(faces),
                max(perms),
            )
    save(out / "stability.csv", rows)
    save(out / "derivatives.csv", checks)


def extra(ms, out, do_shapes=True):
    ps.OUT = auxiliary.OUT = shapes.OUT = out
    ps.screen(ms, "")
    auxiliary.pressures(ms, "")
    if do_shapes:
        shapes.run(ms, "")
