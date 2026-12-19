"""Follow a phase boundary by liquid amount, then check the competing phases."""

import numpy as np
from scipy.optimize import root, brentq
from scipy.special import softmax
from equilibrium import (
    MODEL,
    DATA,
    states,
    R,
    fmt,
    save,
    highT,
    solidus,
    base_H,
    tangent,
    correction,
    OPS,
)

S = "NKR"
A = "F"
B = np.array(DATA[524].x)


def contact(f, b, joint, with_Na, system=S):
    tag = "joint" if joint else "K+R"

    def unpack(z):
        x = softmax(np.r_[z[:2], 0])
        t = z[2] * 1000
        st = states(system, A, MODEL(system, A, x, t), t, joint=joint)
        na = z[3] if with_Na else 0.0
        return x, t, st, na

    def fun(z):
        x, t, st, na = unpack(z)
        gap = (f * x + na * np.array([1.0, 0.0, 0.0]) + (1 - f - na) * st[tag][1] - b)[
            :2
        ]
        return np.r_[
            gap, st[tag][0] / (R * t), [st["N"][0] / (R * t)] if with_Na else []
        ]

    x0 = np.array([0.31, 0.077, 0.613]) if with_Na else b
    z0 = np.r_[
        np.log(x0[:2] / x0[2]), 0.905 if with_Na else 0.93, [0.1] if with_Na else []
    ]
    result = root(fun, z0, tol=1.0e-11)
    assert max(abs(fun(result.x))) < 1e-8
    return unpack(result.x)


def trace(joint=False):
    tag = "joint" if joint else "K+R"
    join = brentq(lambda u: contact(u, B, joint, True)[3], 0.3, 0.95)
    rows = []
    for f in sorted(set(np.linspace(0.0, 1.0, 101)) | {join}, reverse=True):
        x, t, st, n = contact(f, B, joint, f <= join)
        w = 1 - n - f
        v, y = st[tag]
        assert n >= -1.0e-7 and w >= -1.0e-7 and max(h for h, z in st.values()) < 0.0001
        h = base_H(S, A, x, t, "V12") + correction(S, A, x, OPS)[2]
        D = tangent(x)
        eig = 1 + np.linalg.eigvalsh(D.T @ h @ D)[0]
        assert eig > 0
        if f == join:
            x2, t2, st2, _ = contact(f, B, joint, False)
            assert abs(t - t2) < 1e-6 and max(abs(x - x2)) < 1e-7
        rows.append(
            dict(
                model=tag,
                event="liquidus"
                if f == 1
                else "solidus"
                if f == 0
                else "NaF"
                if f == join
                else "",
                T=t,
                f_liq=f,
                f_NaF=n,
                f_mixed=w,
                liquid=fmt(x),
                mixed=fmt(y),
                curvature=eig,
                Na_drive=st["N"][0],
                other_drive=max(v for k, (v, y) in st.items() if k not in [tag, "N"]),
            )
        )
    assert max(np.diff([r["T"] for r in rows])) < 0
    assert abs(rows[0]["T"] - highT(S, A, B, joint=joint)[0]) < 1e-5
    assert abs(rows[-1]["T"] - solidus(S, A, B, joint=joint)[0]) < 1e-5
    return rows


def trough(v):
    def decode(z):
        x = softmax(np.r_[z[:2], 0])
        t = z[2] * 1000
        st = states(S, A, MODEL(S, A, x, t), t)
        return x, t, st

    def fun(z):
        x, t, st = decode(z)
        return [st["N"][0] / R / t, st["K+R"][0] / R / t, st["K+R"][1][-1] - v]

    z = root(fun, [0.0, -1.0, 0.92], tol=1e-10).x
    assert max(abs(np.array(fun(z)))) < 1e-7
    x, t, st = decode(z)
    return dict(
        v=v,
        T=t,
        xNa=x[0],
        xK=x[1],
        xRb=x[2],
        NK_drive=st["NK"][0],
        alignment=x[2] / (1 - x[0]) - v,
        other=max(a for k, (a, y) in st.items() if k not in ["K+R", "N"]),
    )


def run():
    samples = []
    bulk = np.array(DATA[523].x)
    for T in [703.15, 713.15, 723.15]:
        f = brentq(lambda f: contact(f, bulk, False, False, "LKR")[1] - T, 0.85, 1)
        x, t, st, n = contact(f, bulk, False, False, "LKR")
        assert (
            max(v for v, y in st.values()) < 1e-5
            and max(abs(f * x + (1 - f) * st["K+R"][1] - bulk)) < 1e-8
        )
        samples.append(
            dict(
                T=t,
                f_liq=f,
                liquid=fmt(x),
                solid=fmt(st["K+R"][1]),
                Li_drive=st["L"][0],
                LR_drive=st["LR"][0],
            )
        )
    save("LKR", samples)
    rows = trace() + trace(True)
    save("paths", rows)
    a = brentq(lambda v: trough(v)["NK_drive"], 0.02, 0.08)
    b = brentq(lambda v: trough(v)["alignment"], 0.5, 0.9)
    lo = trough(b)
    assert min(trough(b + q)["T"] for q in [-0.001, 0.001]) > lo["T"]
    hi = trough(a)
    x = np.array([hi["xNa"], hi["xK"], hi["xRb"]])
    st = states(S, A, MODEL(S, A, x, hi["T"]), hi["T"])
    M = np.stack([st[k][1] for k in ["N", "NK", "K+R"]])
    lever = np.linalg.solve(M.T, x)
    assert min(lever) < 0 and max(h for h, y in st.values()) < 1e-4
    save(
        "critical",
        [
            dict(event="transition", **hi, Na_NK_KR=fmt(lever)),
            dict(event="aligned", **lo, Na_NK_KR=fmt([lo["xNa"], 0, 1 - lo["xNa"]])),
        ],
    )
    save(
        "trough",
        [trough(v) for v in sorted(set(np.linspace(0.025, 0.99, 120)) | {a, b})],
    )
    rows = []
    for j in [False, True]:
        for k in [0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08]:
            feed = np.array([0.21, k, 0.79 - k])
            t, x, p, _ = solidus(S, A, feed, joint=j)
            u, lab = highT(S, A, feed, joint=j)
            rows.append(
                dict(
                    joint=int(j),
                    xK=k,
                    liquidus=u,
                    solidus=t,
                    width=u - t,
                    first=lab,
                    x=fmt(x),
                )
            )
    save("predictions", rows)


if __name__ == "__main__":
    run()
