"""Recheck invariant identities and feasibility certificates with changed liquid terms."""

import sys
from fractions import Fraction as F
from scipy.optimize import brentq
import numpy as np
from context41 import PLAN, DATA, OUT, save, fmt, states, drives
from surfaces import variants
from study37 import tie, TAGS, locate

sys.path.insert(0, str(PLAN))
from review_checks import (
    A,
    B,
    X,
    Y,
    eL,
    eR,
    real,
    v,
    lam,
    lo,
    hi,
    projected,
    quartic,
    solid,
    dry,
    exact_weights,
)  # noqa:E402


def invariants(models, prefix=""):
    rows = []
    tests = []
    for tag, m in models.items():
        found = {}
        for spec in TAGS:
            a, s, branch, labels, src = spec
            status, ans = tie(spec, m)
            info = dict(
                model=tag, s=s, a=a, branch=branch, phases=labels, status=status
            )
            refs = [src] if src != "D8_56" else ["D8_56", "D8_57", "D8_58"]
            tp = kind = other = levers = mech = mass = err = ""
            y = None
            if ans is not None:
                y, tp, matrix, weights, kind, other, mech = ans
                mass = float(max(abs(weights @ matrix - y)))
                levers = fmt(weights)
                assert mass < 1e-7
                d = states(s, a, m(s, a, y, tp), tp)
                err = max(abs(d[k][0]) for k in labels.split())
                assert err < 1.0e-3
                if status == "ok":
                    found[s, a, branch] = (kind, tp)
            for ref in refs:
                x = t = event = dx = dt = ""
                if ref:
                    xx, t, event = locate(ref)
                    x = fmt(xx)
                    if y is not None:
                        dx = 100 * max(abs(xx - y))
                        dt = tp - t
                rows.append(
                    dict(
                        **info,
                        source=ref,
                        event=event,
                        reported_T=t,
                        reported_x=x,
                        prediction=kind,
                        T_K=tp,
                        x=fmt(y) if y is not None else "",
                        error_K=dt,
                        dx_pp=dx,
                        levers=levers,
                        mass_error=mass,
                        contact_error=err,
                        competitor=mech,
                        other_drive=other,
                    )
                )
        light = found.get(("LKC", "F", "light"), ("", np.nan))
        heavy = found.get(("LKC", "F", "heavy"), ("", np.nan))
        tests.append(
            dict(
                model=tag,
                located=len(found),
                possible=len(TAGS),
                eutectic=light[1],
                peritectic=heavy[1],
                first_kind=light[0],
                second_kind=heavy[0],
                right_sequence=int(
                    light[0] == "eutectic"
                    and heavy[0] == "peritectic"
                    and light[1] < heavy[1]
                ),
            )
        )
    save(OUT / (prefix + "invariants.csv"), rows)
    save(OUT / (prefix + "sequence.csv"), tests)


def weights():
    y = (0, 1 - v, v)
    dirs = np.array([[0, 1], [-1, -1], [1, -1]], dtype=object)
    assert all(z == 0 for z in (projected(A, y) + lam * projected(B, eL)) @ dirs)
    w4 = exact_weights(
        [
            hi * projected(A, (0, F(1, 2), F(1, 2))),
            hi * projected(B, eL),
            -lo * quartic(X),
            -lo * quartic(Y),
        ]
    )
    r = F(957, 1880)
    w3 = exact_weights(
        [
            projected(A, (0, 1 - r, r)) @ dirs,
            projected(B, eL) @ dirs,
            projected(B, eR) @ dirs,
        ]
    )
    return real(w4), real(w3), float(r)


def bounds(models, prefix=""):
    out = []
    w4, w3, r = weights()
    for W in [2500.0, "collective"]:
        plane = dry(W, B, lo)
        for tag, m in models.items():

            def mu(x, t):
                return m("LKR", "F", real(x), float(t))

            def pure(x, t):
                d = drives("LKR", "F", mu(x, t), float(t))
                return np.array([d[k] for k in "LKR"])

            def trial(t, u=v):
                y = real([0, 1 - u, u])
                return y @ (pure(A, t) - solid(u, t, W))

            def combined(t):
                return trial(t) + float(lam) * pure(B, t)[0]

            z = float(hi)
            y0 = combined(z)
            temp = ""
            if y0 > 0 and combined(1000) < 0:
                temp = brentq(combined, z, 1000)
            margin = w3 @ [trial(z, r), *pure(B, z)[[0, 2]]]
            vertices = [
                trial(z, 0.5),
                pure(B, z)[0],
                *[real(x) @ (plane - mu(x, lo)) for x in (X, Y)],
            ]
            m4 = w4 @ vertices
            out.append(
                dict(
                    model=tag,
                    solid=W,
                    drive_523=trial(z),
                    drive_517=pure(B, z)[0],
                    lower_drive=y0 / (1 + float(lam)),
                    zero_T=temp,
                    peak_floor=temp - DATA[517].t if temp else "",
                    alternative=margin,
                    quartic=m4,
                    required_dH_kJmol=m4 / ((1 - float(lo / hi)) * sum(w4[2:])) / 1000
                    if m4 > 0
                    else "",
                    quartic_trials=fmt(vertices),
                )
            )
    save(OUT / (prefix + "pair_bounds.csv"), out)
    return out


if __name__ == "__main__":
    for r in bounds(variants()):
        if r["model"] in [
            "study38",
            "SP",
            "SPplus",
            "pair38",
            "replace_LR-F",
            "replace_KR-F",
            "replace_LK-F",
            "drop_overlap",
        ]:
            print(
                *[
                    r[k] if isinstance(r[k], str) else round(r[k], 2)
                    for k in [
                        "model",
                        "solid",
                        "lower_drive",
                        "peak_floor",
                        "alternative",
                        "quartic",
                        "required_dH_kJmol",
                    ]
                ],
                flush=True,
            )
    invariants(variants())
