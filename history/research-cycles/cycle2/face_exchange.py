"""Counterfactual binary replacements including transferred phase effects."""

import numpy as np
from context41 import (
    DATA,
    IDS,
    upper,
    R,
    states,
    OUT,
    save,
    scores,
    records,
    tables,
    compare,
    fmt,
    tangent,
)
from surfaces import variants, local_pairs


def predict(model, s, a, x, t):
    pred, phase = upper(model, s, a, x)
    mu = model(s, a, x, t)
    obs = states(s, a, mu, t)
    win = max(obs, key=lambda k: obs[k][0])
    w = obs[win][0]
    # driving force at the original reference, regardless of temperature bias
    st = model.state(s, a, x, t)
    d = tangent(x)
    vals = 1 + np.linalg.eigvalsh(d.T @ st.h @ d) / (R * t)
    return dict(
        predicted_K=pred,
        phase=phase,
        error_K=pred - t,
        obs_phase=win,
        drive=w,
        trial_y=fmt(obs[win][1]),
        gex_Jmol=st.g,
        Hex_Jmol=st.enthalpy,
        Cpex=st.cp,
        curv_min=vals[0],
        curv_max=vals[-1],
    )


def series():
    for i in IDS:
        q = DATA[i]
        yield str(i), q.s, q.a, np.array(q.x), q.t
    for i, s, a, x, t, *other in tables():
        if not other[-1]:
            yield i, s, a, x, t


def calculate():
    models = variants()
    cache = {}
    rows = []
    for i, s, a, x, t in series():
        possible = frozenset(key for u, v, key in local_pairs(s, a))
        for tag, m in models.items():
            key = (i, m.swap & possible, tuple(m.keep) if len(s) >= 3 else ())
            if key not in cache:
                cache[key] = predict(m, s, a, x, t)
            y = cache[key]
            if tag in ("study38", "SP") and i.isdigit():
                assert (
                    abs(float(records[int(i)][tag + "_error_K"]) - y["error_K"])
                    < 1.0e-6
                )
            if tag == "study38":
                baseline = y
            rows.append(
                dict(
                    id=i,
                    system=s + "-" + a,
                    n_cations=len(s),
                    T_K=t,
                    model=tag,
                    **y,
                    delta_K=y["predicted_K"] - baseline["predicted_K"],
                    delta_drive=y["drive"] - baseline["drive"],
                    change_phase=int(y["phase"] != baseline["phase"]),
                )
            )
    assert len(rows) == 396 * len(models)
    save(OUT / "temperatures.csv", rows)
    return rows


def lookup(rows):
    return {(r["id"], r["model"]): r for r in rows}


def panel_scores(ref, tag, ids, panel):
    E = [ref[str(i), tag] for i in ids]
    baseline = np.array([ref[str(i), "study38"]["error_K"] for i in ids])
    err = np.array([r["error_K"] for r in E])
    before = np.abs(baseline)
    after = np.abs(err)
    change = np.array([r["delta_K"] for r in E])
    return dict(
        **scores(ids, err, tag, panel),
        base_rms=np.mean(baseline**2) ** 0.5,
        base_peak=max(before),
        base_pass=int(np.sum(before < 10)),
        max_change=max(abs(change)),
        change_id=ids[np.argmax(abs(change))],
        phase_switches=sum(r["change_phase"] for r in E),
        severe_new=int(np.sum((before <= 40) & (after > 40))),
        severe_fixed=int(np.sum((before > 40) & (after <= 40))),
        new_fails=int(np.sum((before < 10) & (after >= 10))),
        new_passes=int(np.sum((before >= 10) & (after < 10))),
        worst_degradation=max(after - before),
        degrade_id=ids[np.argmax(after - before)],
        min_curvature=min(r["curv_min"] for r in E),
    )


def summarize(rows):
    ref = lookup(rows)
    ss = []
    tab = []
    binary = []
    for tag, m in variants().items():
        for name, ids in [
            ("full", IDS),
            ("binary", [i for i in IDS if len(DATA[i].s) == 2]),
            ("higher", [i for i in IDS if len(DATA[i].s) > 2]),
        ]:
            ss.append(panel_scores(ref, tag, ids, name))
        if tag.startswith("replace_"):
            pair, a = next(iter(m.swap))
            for nm, count in [("face", 2), ("descendants", 3)]:
                subset = [
                    i
                    for i in IDS
                    if DATA[i].a == a
                    and set(pair) <= set(DATA[i].s)
                    and min(3, len(DATA[i].s)) == count
                ]
                if subset:
                    binary.append(panel_scores(ref, tag, subset, nm))
        for i, s, a, x, t, width, source, mode, table, original in tables():
            tab.append(
                dict(
                    **ref[i, tag],
                    width_K=width,
                    family=source,
                    mode=mode,
                    original=original,
                    table=table,
                )
            )
    save(OUT / "scores.csv", ss)
    save(OUT / "pair_effects.csv", binary)
    save(OUT / "numerical_scores.csv", compare(tab))
    for q in ss:
        if q["panel"] == "full" and (
            not q["model"].startswith("replace") or q["rms_K"] < 15.16
        ):
            print(
                q["model"],
                *[
                    round(q[k], 3)
                    for k in [
                        "rms_K",
                        "equal_system_rms_K",
                        "peak_K",
                        "below10",
                        "above40",
                        "all_pass",
                        "severe_new",
                        "min_curvature",
                    ]
                ],
                flush=True,
            )


if __name__ == "__main__":
    summarize(calculate())
