"""Rebuild the thermodynamic review tables. Run at the repository root."""

from pathlib import Path
import csv
import json
import math
import numpy as np
from scipy.optimize import brentq
from saltbounds.properties import Family, D, J, R, iv, field, intersection, drops
from saltbounds.scenarios import candidate, Example, anchor_check, standard
from saltbounds.data import require
from saltbounds.crystals import solve
from saltbounds.metrics import scores
from saltbounds.thermo import heat

dest = Path("results")
source = Path("history/research-cycles/frontiers/results/forecast")
hot = D("1070.51")


def save(name, data):
    with (dest / (name + ".csv")).open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def report(f, x, s, t):
    ans = {}

    def calc(name, form, exp=False):
        if form.terms:
            l, u = f.bounds(form)
        else:
            l = u = form.const
        if exp:
            l, u = iv.exp(l), iv.exp(u)
        # decimal values bracket the intervals, verified before reporting
        for k, r, sg in [("lo", l, -1), ("hi", u, 1)]:
            value = round(float(r.mid), 9) + sg * 1e-8
            require((J(D(value)) - r) * sg > 0, "rounding")
            ans[name + "_" + k] = value

    calc("a", f.activity(x, s, t), True)
    calc("partial_H", f.h(x, s))
    calc("partial_S", field(0, x, s).times(-R))
    calc("H582", f.molar(D(".582")))
    return ans


def calculations():
    estimates = []
    examples = []
    saved = []
    for mode, L, width, probe, bracket, shift in [
        ("fixed", 24, None, ".5821", None, False),
        ("free", 12, None, ".5821", None, False),
        ("printed", 12, None, ".5821", None, False),
        ("prose", 12, None, ".5821", None, False),
        ("shared", 12, None, ".5821", None, False),
        ("shared", 24, None, ".5821", None, False),
        ("fixed", 24, 2.3, ".5821", (".582", ".5822"), False),
        ("printed", 12, 2.3, ".58225", (".582", ".5824"), False),
        ("shared", 12, 2.3, ".5821", (".5818", ".5835"), False),
        ("shared", 12, 2, ".5824", (".5822", ".5832"), False),
        ("prose", 12, 2, ".5824", (".5822", ".5828"), False),
        ("fixed", 30, 2, ".5823", (".5815", ".583"), False),
        ("fixed", 24, None, ".5821", None, True),
        ("shared", 12, None, ".5821", None, True),
    ]:
        config = dict(mode=mode, L=L, event_width=width, shift=shift)
        # Trials with a specified invariant use sufficient conditions at
        # a probe for examples, necessary inequalities only for outer bounds.
        family = Family(mode, L, 200, shift)
        trial = Family(
            mode,
            L,
            200,
            shift,
            onset=intersection(width) if width else None,
            probe=probe,
        )
        if bracket:
            family.constrain_invariant(*bracket, intersection(width)[1])
        for x, s, t in [
            (D(".582"), 0, D(900)),
            (D(".4"), 1, D(900)),
            (D(".725"), 0, hot),
        ]:
            row = dict(
                **config, x=float(x), solid=s, T=float(t), **report(family, x, s, t)
            )
            for sg, k in [(-1, "lo"), (1, "hi")]:
                example = candidate(trial, trial.activity(x, s, t).times(sg))
                vals = example.check()
                value = example.activity(float(x), s, float(t))
                require(row["a_lo"] < value < row["a_hi"], "outside certified range")
                row["example_" + k] = value
                params = dict(**config, x=float(x), solid=s, T=float(t), direction=sg)
                examples.append(dict(**params, **vals))
                saved.append(
                    dict(
                        **params,
                        probe=probe,
                        grid=[str(z) for z in trial.grid],
                        values=example.v.tolist(),
                    )
                )
            estimates.append(row)
        print(config, flush=True)
    save("properties", estimates)
    save("examples", examples)
    (dest / "curves.json").write_text(json.dumps(saved, indent=1) + "\n")
    # Recheck the exclusion at 625.39 and 625.30 K for all labeled curves.
    for mode, x, t, shift in [
        ("fixed", ".58209", "625.39", False),
        ("fixed", ".58209", "625.39", True),
        ("printed", ".58218", "625.30", False),
    ]:
        f = Family(mode, mesh=400, shift=shift)
        for s in (0, 1):
            require(f.bounds(f.dr(D(x), s, D(t)))[0] > 0, "eutectic exclusion failed")


def verify_saved():
    records = json.loads((dest / "curves.json").read_text())
    with (dest / "examples.csv").open() as fp:
        original = list(csv.DictReader(fp))
    require(len(records) == len(original) == 84, "incomplete examples")
    for r, row in zip(records, original, strict=True):
        for key in (
            "mode",
            "L",
            "event_width",
            "shift",
            "x",
            "solid",
            "T",
            "direction",
        ):
            value = r[key]
            require(
                row[key] == ("" if value is None else str(value)), "scenario mismatch"
            )
        width = r["event_width"]
        f = Family(
            r["mode"],
            r["L"],
            200,
            r["shift"],
            onset=intersection(width) if width else None,
            probe=r["probe"],
        )
        require(list(map(str, f.grid)) == r["grid"], "grid mismatch")

        checked = Example(f, np.array(r["values"])).check()
        for k, v in checked.items():
            if v is None:
                require(not row[k], "unexpected pure transfer")
            else:
                require(abs(v - float(row[k])) < 1e-6, "curve mismatch")


def screen():
    """Retrospective search on a finite mesh. Only report() supplies outer bounds."""
    rows = []
    families = [Family(mode, mesh=100) for mode in ("fixed", "shared")]
    for t in (900, 995.15, 1070.51, 1100):
        for j in range(13 if t == 900 else 12, 33):
            x = D(j) / 40
            for s in (0, 1):
                bounds = []
                for family in families:
                    form = family.activity(x, s, t)
                    for sign in (-1, 1):
                        answer = family.solve(form.times(sign))
                        require(answer.success, answer.message)
                        bounds.append(float(form.const.mid) - sign * answer.fun)
                a, b, c, d = bounds
                rows.append(
                    dict(
                        T=t,
                        x=float(x),
                        solid=s,
                        fixed_log_lo=a,
                        fixed_log_hi=b,
                        shared_log_lo=c,
                        shared_log_hi=d,
                        gap=max(a - d, c - b),
                    )
                )
    save("screen", rows)


def crystal_examples():
    seed = {f"B{i}": int(i < 7) for i in range(1, 15)}
    archive = []
    rows = [
        solve(w, s, seed, archive=archive) for w in [24700, 100000] for s in [-1, 1]
    ]
    save("crystals", rows)
    (dest / "crystal_curves.json").write_text(json.dumps(archive, indent=1) + "\n")


def extras():
    screen()
    save("standards", anchor_check(False) + anchor_check(True))
    crystal_examples()
    rows = []
    for mode in ["printed", "prose", "shared"]:
        raw = drops(mode)
        a, b, c = [z[0] for z in raw]
        lam = (b - a) / (c - a)
        co = [lam - 1, 1, -lam]
        for name, div in [
            ("cubic", [x * (1 - x) for x in (a, b, c)]),
            ("raw", [(b - a) * (c - b)] * 3),
        ]:
            weights = [q / z for q, z in zip(co, div)]
            val, spread, k, l = [
                sum((abs(w) if j == 2 else w) * r[j] for w, r in zip(weights, raw))
                for j in (1, 2, 3, 4)
            ]
            prediction = sum(
                w * x * (1 - x) * (-17570 - 377 * x) for w, (x, *_) in zip(weights, raw)
            )
            if name == "raw":
                require(k == l == 0, "affine cancellation")
            rows.append(
                dict(
                    mode=mode,
                    test=name,
                    value=float(val),
                    width=float(spread),
                    K=float(k),
                    Li=float(l),
                    heatlaw=float(prediction),
                    ratio=float(abs(val) / (spread + abs(k) + abs(l))),
                )
            )
    save("heat_contrasts", rows)
    scores_out = []
    external = {0.03: 1038, 0.05: 1030, 0.95: 865, 0.97: 872}
    for label, name, w in [
        ("fixed", "basin_curve", None),
        ("printed", "joint_curve", None),
        ("W24.7", "regular_curves", 24700),
        ("W100", "regular_curves", 100000),
    ]:
        with (source / (name + ".csv")).open() as fp:
            ts = {
                round(float(r["x"]), 6): float(r["T"])
                for r in csv.DictReader(fp)
                if w is None or int(r["W"]) == w
            }
        scores_out.append(
            dict(
                model=label,
                **{str(x): ts[x] for x in external},
                **scores([ts[x] - t for x, t in external.items()]),
            )
        )
    save("terminal", scores_out)
    with (source / "across.csv").open() as fp:
        past = list(csv.DictReader(fp))
    for r in past:
        x = float(r["x"])

        def eq(t):
            return max(
                standard(s, t)
                + math.log(x if s else 1 - x)
                + float(heat(s, x)) / (float(R) * t)
                + (s - x) ** 2 * (7.627 - 4.958 * (2 * x + s - 1)) / float(R)
                for s in (0, 1)
            )

        r["recomputed_SP"] = brentq(eq, 600, 1100)
        r["difference"] = r["recomputed_SP"] - float(r["SP"])
    save("historical", past)
    rows = []
    for mode in ["fixed", "printed", "shared"]:
        f = Family(mode, mesh=200)
        for x, s, t in [
            (".95", 1, "913.15"),
            (".4", 1, "913.15"),
            (".4", 1, "995.15"),
            (".582", 0, "995.15"),
            (".725", 0, "900"),
        ]:
            l, u = f.bounds(f.activity(D(x), s, D(t)))
            rows.append(
                dict(
                    mode=mode,
                    x=x,
                    s=s,
                    t=t,
                    lo=float(iv.exp(l).mid),
                    hi=float(iv.exp(u).mid),
                    direct_mV_lo=float(l.mid) * float(R) * float(t) / 96.485,
                    direct_mV_hi=float(u.mid) * float(R) * float(t) / 96.485,
                )
            )
    save("isotherms", rows)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="check saved curves without regenerating the results",
    )
    if not parser.parse_args().verify_only:
        dest.mkdir(exist_ok=True)
        calculations()
        extras()
    verify_saved()
    print("Verified saved curves.")
