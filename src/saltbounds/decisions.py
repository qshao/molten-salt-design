"""Information supplied by calibration, early events and selected feeds."""

import numpy as np
from scipy.optimize import brentq
from .data import observations, require
from .thermo import D, J
from .scenarios import Example, candidate
from .properties import Family, Form, events, intersection, drops

set1 = ("B3", "B4", "B7", "B10", "B11", "B12", "B13")


def interval(keys, width=2):
    data = events()
    return max(data[k] for k in keys) - D(width), min(data[k] for k in keys) + D(width)


def calibration(mesh):
    family = Family("shared", mesh=mesh)
    family.constrain_invariant(".5822", ".5832", intersection(2)[1])
    h = family.molar(".582")
    k = Form(J(0), (), (1, 0))
    li = Form(J(0), (), (0, 1))
    three = h
    for w, (x, *_) in zip(["-.011826", "-1.047557", ".061766"], drops("shared")):
        three = three + family.molar(x).times(D(w))
    rows = []
    for name, target, ceiling in [
        ("Li displacement", li, 1),
        ("unconditioned", h, 1320),
        ("K reference", h + k.times(770), 620),
        ("Li reference", h + li.times(1526), 970),
        ("both references", h + k.times(681) + li.times(1087), 139),
        (
            "KCl .725 1070.51",
            h + family.activity(".725", 0, "1070.51").times(5377),
            202,
        ),
        ("KCl .582 900", h + family.activity(".582", 0, 900).times(8550), 490),
        ("LiCl .4 900", h + family.activity(".4", 1, 900).times(9062), 390),
        ("three integral heats", three, 7),
    ]:
        lo, hi = family.bounds(target)
        require(hi - lo < ceiling, "calibration bound")
        if name == "Li displacement":
            require(hi < 0, "zero reference test")
        if mesh == 200 and name == "unconditioned":
            require(lo > -3734 and hi < -2443, "heat bound")
        rows.append(
            dict(
                mesh=mesh,
                objective=name,
                lo=float(lo.mid),
                hi=float(hi.mid),
                width=float((hi - lo).mid),
            )
        )
    return rows


def paired(kind, *, first_x=None):
    data = observations()
    if kind == "set1":
        train = {k: data[k] for k in set1}
        offsets = np.array([-0.99, -0.94])
        x, s = 0.8, 1
    elif kind == "B11":
        train = {k: v for k, v in data.items() if k != "B11"}
        offsets = np.array([-0.13, -0.19])
        x, s = 0.4, 0
    elif kind == "calibration":
        train = data
        offsets = np.array([-0.50905, -0.34004])
        x, s = 0.582, None
    else:
        raise ValueError("unknown question")
    f = Family(
        "shared",
        mesh=200,
        train=train,
        first_x=first_x,
        onset=None if kind == "set1" else interval(train),
        probe=".5824",
    )
    if kind == "set1":
        # Sufficient condition for examples, keeps B7 clear of the crossing.
        d = f.dr(".58", 1, "630.15")
        f.A = np.vstack([f.A, f.vector(d)])
        f.b = np.r_[f.b, -float(d.const.mid)]
    f.b = f.b - f.A[:, -2:] @ offsets
    f.A[:, -2:] = 0
    pair = []
    for sign in [-1, 1]:
        t = 830
        for _ in range(1 if s is None else 5):
            objective = f.molar(x) if s is None else f.activity(x, s, t)
            result = f.solve(objective.times(sign), stable=True)
            require(result.success, result.message)
            v = result.x.copy()
            v[-2:] = offsets
            e = Example(f, v)
            t = e.liquidus(x)
        row = e.check(train)
        if f.onset:
            require(row["early_max"] < 2, "early event mismatch")
        else:
            row["early_max"] = row["early_rms"] = None
        xl = fs = None
        if kind == "B11":
            xl, fs = 0.4, 0.0
            if t > 830:
                xl = brentq(lambda u: e.liquidus(u) - 830, 0.4, 0.5)
                require(
                    e.drive(xl, 830)[1] < 0 and abs(e.drive(xl, 830)[0]) < 1e-9,
                    "KCl saturation",
                )
                fs = 1 - 0.4 / xl
            else:
                require(max(e.drive(0.4, 830)) < 0, "liquid")
        pair.append((dict(case=kind, sign=sign, T=t, xL830=xl, solid830=fs, **row), e))
    return pair


def design():
    data = observations()
    train = {k: data[k] for k in set1}
    f = Family("shared", mesh=200, train=train)
    f.constrain_invariant(".58138", ".58451", interval(train)[1])
    # Rounded outward after the search. Verify signs again at exact decimals.
    limits = {
        "B1": (837, 846.2),
        "B2": (777.8, 790.9),
        "B5": (642.6, 646.3),
        "B6": (627.4, 631.1),
        "B8": (662.7, 672.6),
        "B9": (664, 674),
        "B14": (1002.3, 1009.5),
    }
    require(set(limits) == set(data) - set(train), "partition")
    rows = []
    for key, (lo, hi) in limits.items():
        x = data[key][0]
        positive = max(f.bounds(f.dr(x, s, lo))[0] for s in (0, 1))
        negative = max(f.bounds(f.dr(x, s, hi))[1] for s in (0, 1))
        require(positive > 0 and negative < 0, "root bounds")
        r = (D(hi) - D(lo)) / 2 + 2
        require(r <= D("8.55"), "allowance")
        rows.append(
            dict(
                key=key,
                x=float(x),
                lo=lo,
                hi=hi,
                mid=(lo + hi) / 2,
                radius=float(r),
                lower_sign=float(positive.mid),
                upper_sign=float(negative.mid),
            )
        )
    for row in rows:
        row["error"] = row["mid"] - float(data[row["key"]][1])
    return rows


def contraction(first, z, bracket):
    hi = intersection(2 * D(z))
    f = Family("shared", mesh=200, scale_width=z, first_x=first)
    f.constrain_invariant(*bracket, hi[1])
    lo, up = f.bounds(f.molar(".582"))
    probe = Family(
        "shared", mesh=200, onset=hi, probe=".5824", scale_width=z, first_x=first
    )
    a, b = [candidate(probe, probe.molar(".582").times(s)) for s in (-1, 1)]
    ac, bc = a.check(), b.check()
    require(max(ac["early_max"], bc["early_max"]) < 2 * z, "contracted arrest")
    gap = bc["H582"] - ac["H582"]
    require(0 < gap < float((up - lo).mid), "contraction consistency")
    return dict(
        first=first or "250/999",
        scale=z,
        xlo=bracket[0],
        xhi=bracket[1],
        gap=gap,
        upper=float((up - lo).mid),
        low_H=ac["H582"],
        high_H=bc["H582"],
    )
