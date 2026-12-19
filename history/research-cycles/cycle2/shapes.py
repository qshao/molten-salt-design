"""Replay resolved slopes, bends and phase switches from independent digitization ranges."""

import numpy as np
from context41 import MATH, read, save, OUT, upper
from surfaces import variants, local_pairs
from study37 import section, limits, deriv

PANELS = ["6a", "6b", "8a", "8b", "10a", "10b", "10c", "10d"]


def run(models=None, prefix=""):
    if models is None:
        models = variants()
    measurements = read(MATH / "liquidus37/results/points.csv")
    contrasts = []
    summary = []
    turns = []
    curves = []
    for panel in PANELS:
        obs = [z for z in measurements if z["law"] == "JV12" and z["panel"] == panel]
        s = obs[0]["s"]
        w = np.array(
            [[float(q[k]) for k in ("x", "xlo", "xhi", "T", "lo", "hi")] for q in obs]
        )
        scenario = "S5" if s == "LNC" else "printed"
        contrasts0 = []
        for order in [1, 2]:
            for idx in range(len(w) - order):
                a = w[idx : idx + order + 1]
                low, high = limits(a)
                contrasts0.append((order, idx, int(low > 0) - int(high < 0)))
        memo = {}
        valid = frozenset(key for i, j, key in local_pairs(s, "F"))
        for tag, model in models.items():
            key = (model.swap & valid, model.keep) if hasattr(model, "swap") else tag
            if key not in memo:

                def point(z):
                    x = section(panel, z / 100, scenario)
                    t, phase = upper(model, s, "F", x)
                    return t, phase

                preds = np.array([point(z)[0] for z in w[:, 0]])
                samples = [(u, *point(u)) for u in np.linspace(w[0, 0], w[-1, 0], 121)]
                memo[key] = preds, samples
            preds, samples = memo[key]
            turns0 = []
            for q0, q1, q2 in zip(samples, samples[1:], samples[2:]):
                if (q1[1] - q0[1]) * (q2[1] - q1[1]) < 0:
                    turns0.append(
                        dict(
                            model=tag,
                            panel=panel,
                            x=q1[0],
                            temperature=q1[1],
                            phase=q1[2],
                            extremum="min" if q0[1] > q1[1] else "max",
                            switch=int(q0[2] != q2[2]),
                            left=q0[2],
                            right=q2[2],
                        )
                    )
            turns.extend(turns0)
            curves.extend(
                dict(model=tag, panel=panel, x=u, temperature=t, phase=k)
                for u, t, k in samples
            )
            check = {1: [], 2: []}
            for order, idx, sign in contrasts0:
                a = w[idx : idx + order + 1]
                dy = deriv(a[:, 0], preds[idx : idx + order + 1])
                correct = int(np.sign(dy) == sign) if sign else ""
                contrasts.append(
                    dict(
                        model=tag,
                        panel=panel,
                        order=order,
                        start=a[0, 0],
                        stop=a[-1, 0],
                        obs_value=deriv(a[:, 0], a[:, 3]),
                        resolved=sign,
                        predicted=dy,
                        correct=correct,
                    )
                )
                if sign:
                    check[order].append(correct)
            err = preds - w[:, 3]
            summary.append(
                dict(
                    model=tag,
                    panel=panel,
                    n=len(err),
                    rms=np.mean(err**2) ** 0.5,
                    worst=max(abs(err)),
                    below10=sum(abs(err) < 10),
                    slopes=len(check[1]),
                    right_slopes=sum(check[1]),
                    bends=len(check[2]),
                    right_bends=sum(check[2]),
                    turns=len(turns0),
                    within_phase=sum(q["switch"] == 0 for q in turns0),
                    switches=sum(x[2] != y[2] for x, y in zip(samples, samples[1:])),
                )
            )
        print(panel, len(memo), flush=True)
    counts = []
    for name in models:
        rows = [q for q in summary if q["model"] == name]
        c = {
            k: sum(r[k] for r in rows)
            for k in [
                "n",
                "below10",
                "slopes",
                "right_slopes",
                "bends",
                "right_bends",
                "turns",
                "within_phase",
                "switches",
            ]
        }
        assert c["slopes"] == 45 and c["bends"] == 3
        counts.append(dict(model=name, **c))
    save(OUT / (prefix + "shape_counts.csv"), counts)
    save(OUT / (prefix + "shape_systems.csv"), summary)
    save(OUT / (prefix + "shape_signs.csv"), contrasts)
    save(OUT / (prefix + "shape_turns.csv"), turns)
    save(OUT / (prefix + "shape_curves.csv"), curves)


if __name__ == "__main__":
    run()
