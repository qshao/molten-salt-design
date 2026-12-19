"""Replay all hot value exclusions by explicit solid combinations, no LP."""

import numpy as np
from context41 import DATA, OUT, read, save, R, drives
from hull41 import options
from insertion import hmix


def solid(s, a, x, t, W):
    d = drives(s, a, np.zeros(len(x)), t)
    if s in ["LC", "LR"]:
        assert a == "Cl"
        z = 2 / 3 if s == "LC" else 0.5
        c = x[1] / z
        assert 0 < c < 1
        return -(1 - c) * d["L"] - c * d[s]
    if s == "LNR":
        assert a == "F"
        z = 0.037
        n = x[1] / (1 - z)
        c = 2 * (x[0] - n * z)
        r = x[2] - c / 2
        assert min(n, c, r) > 0 and abs(n + c + r - 1) < 1.0e-12
        g = -z * d["L"] - (1 - z) * d["N"] + R * t * hmix(z) + 18895 * z
        return n * g - c * d["LR"] - r * d["R"]
    assert s in ["KR", "NKR", "RC"] and a == "F"
    m = x[-2:].sum()
    q = x[-1] / m
    b = q * (1 - q)
    w = 2000 if s == "RC" else 2500
    c = 16 * R * np.log(1.5) * (t - 1098) if W == "collective" else 0.0
    return -x @ [d[k] for k in s] + m * (R * t * hmix(q) + b * (w + c * b))


def run():
    out = []
    for r in read(OUT / "selector_dry.csv"):
        i = int(r["id"])
        q = DATA[i]
        x = np.array(q.x)
        t = q.t + float(r["B_K"])
        g = solid(q.s, q.a, x, t, r["solid"])
        u, v = options(q.s, q.a, x, t)
        p = min(x @ a for a in u) + min(x @ b for b in v)
        assert p > g and abs(p - g - float(r["margin"])) < 0.1
        out.append(
            dict(
                id=i,
                solid=r["solid"],
                B_K=r["B_K"],
                T=t,
                g_solid=g,
                g_min=p,
                margin=p - g,
            )
        )
    assert len(out) == 45
    save(OUT / "dry41.csv", out)
    print(len(out), "direct all-solid tests pass")


if __name__ == "__main__":
    run()
