"""Continuous interval verification on local Li-Na-Cs liquid compositions.

Check the scalar composition Hessian in ideal metric and trial-phase
fusion enthalpies from the published constants and inherited prefactors.
"""

import numpy as np
from itertools import combinations
from mpmath import iv
from context42 import OUT, save, OPS, V12, variants, tangent, R
from boxes42 import exact as Q, up, down, feeds
from interval41 import inputs, params, empirical, fusion_coeffs
from limits42 import enthalpy
from verify_branch import Jet

iv.dps = 40
I = iv.mpf
J = range(3)
s = "LNC"
D, K, W, TERMS, CHI, C = inputs(s)
V = I(float(params(V12, s, "F")[1][0]))
assert OPS[s, "F"] == "m10"
RR = I(R)


def parameters(t, name):
    rt = RR * t
    z = {}
    for i, j in combinations(J, 2):
        if name == "SP":
            p, w = empirical(s[i] + s[j], "F")
            z[i, j] = [I(a) - t * I(b) for a, b in zip(p, w)], list(map(I, p))
        else:
            assert name == "study38"
            g = W[i][j] + rt * CHI[i][j]
            h = W[i][j]
            for matrix, E, off in TERMS:
                e = E[i][j]
                m = matrix[i][j]
                u = iv.exp(e / rt - off)
                q = 1 / (1 + iv.exp(off))
                g += m * (e * q - rt * iv.ln((1 + u) / (1 + iv.exp(-off))))
                h += m * e * (q - u / (1 + u))
            z[i, j] = [g], [h]
    return z


def evaljet(x, d, t, name, z, heat):
    y = [Jet(a, b) for a, b in zip(x, d)]
    out = Jet(I(0))
    for i, j in combinations(J, 2):
        c = z[i, j][int(heat)]
        u = (1 + y[i] + y[j] * (-1)) * I(0.5)
        v = c[-1]
        for a in c[-2::-1]:
            v = u * v + a
        if name == "study38":
            v = y[i] * C[i][j] + y[j] * C[j][i] + v
        out += y[i] * y[j] * v
    if name == "study38":
        variance = sum(y[i] * K[i] for i in J)
        v = sum(y[i] * (K[i] * (D[i] - 5)) for i in J)
        opt = v * variance.inv()
        # Stationary variance, including the derivative of the shared coordinate.
        out += sum(
            y[i] * (K[i] / 12) * (opt + 5 + (-D[i])) * (opt + 5 + (-D[i])) for i in J
        )
        if not heat:
            block = Jet(V)
            for e in y:
                block *= 1 + (e * (-12)).exp() * (-1)
            q = y[1] + y[0] * (-1)
            p = (q.exp() + (q * (-1)).exp()) * I(0.5)
            out += (1 + block).log() * (-RR * t / 6) + y[0] * y[1] * y[2] * p.log() * (
                -6 * RR * t
            )
    return out


def melt(i, t):
    a, b, c, e, f = fusion_coeffs()[{"N": "NaF", "L": "LiF"}[i]]
    return a - c * t * t - e * t + 2 * f / t


def check(x, t, name):
    z = parameters(t, name)

    def dd(a, b):
        return evaljet(x, [I(a), I(b), I(-a - b)], t, name, z, False).h / (RR * t)

    a, c, u = dd(1, 0), dd(0, 1), dd(1, -1)
    b = (a + c - u) / 2
    tr = x[0] * x[2] * a + x[1] * x[2] * c + x[0] * x[1] * u
    det = x[0] * x[1] * x[2] * (a * c - b * b)
    v = iv.sqrt((tr**2 - 4 * det).b)
    eig = (1 + (tr - v) / 2, 1 + (tr + v) / 2)
    H = []
    for r in [I(0), Q(".085")]:
        y = [r, 1 - r, I(0)]
        j = evaljet(x, [e - f for e, f in zip(y, x)], t, name, z, True)
        H.append(j.x + j.d + (1 - r) * melt("N", t) + r * (melt("L", t) - 18895))
    return eig, H


def consistency(name):
    m = variants()[name]
    cases = []
    for xx in [[0.21, 0.40, 0.39], [0.207, 0.38, 0.413], [0.219, 0.406, 0.375]]:
        x = np.array(xx)
        d = tangent(x)
        t = 1010.0
        E, H = check(list(map(I, x)), I(t), name)
        q = m.state(s, "F", x, t)
        p = 1 + np.linalg.eigvalsh(d.T @ q.h @ d) / (R * t)
        other = [enthalpy(m, x, k, t - 0.1, t + 0.1) for k in ("N", "LN")]
        D = np.max(np.abs(p - np.array([float(e.mid) for e in E])))
        err = np.max(np.abs(np.array(other) - np.array([float(e.mid) for e in H])))
        assert D < 1.0e-10 and err < 0.003
        cases.append(dict(model=name, x="/".join(map(str, x)), eigen=D, enthalpy=err))
    return cases


def verify(name):
    # Rectangular enclosure of all interpolation paths, plus wider composition scenarios.
    a, b = feeds(4, 1, "wide", "0.2", 100, 0)
    cr = feeds(4, 1, "inverse", 0, 100, ".005")
    all_x = a + b + cr[0] + cr[1]
    limits = [(Q(min(z)).a, Q(max(z)).b) for z in zip(*all_x)]

    def hull(a, b):
        return a + I([0, 1]) * (b - a)

    rows = []

    def split(box, depth=0):
        t0, t1 = box[2]
        zz = [hull(*box[i]) for i in [0, 1]]
        z = 1 - sum(zz)
        if z.a > limits[2][1] or z.b < limits[2][0]:
            return
        xx = zz + [z]
        t = hull(t0, t1)
        E, H = check(xx, t, name)
        if (E[0] > 0.20 and E[1] < 2 and min(v.a for v in H) > 15000) or depth == 18:
            rows.append(
                dict(
                    name=name,
                    depth=depth,
                    Llo=down(xx[0]),
                    Lhi=up(xx[0]),
                    Nlo=down(xx[1]),
                    Nhi=up(xx[1]),
                    Tlo=down(t),
                    Thi=up(t),
                    low=down(E[0]),
                    high=up(E[1]),
                    HN=down(H[0]),
                    HLN=down(H[1]),
                )
            )
            return
        j = depth % 3
        aa, bb = box[j]
        half = (aa + bb) / 2
        for sub in [(aa, half.b), (half.a, bb)]:
            split(box[:j] + [sub] + box[j + 1 :], depth + 1)

    split(limits[:2] + [(I(980), I(1042))])
    return rows


if __name__ == "__main__":
    checks = []
    rows = []
    for k in ["study38", "SP"]:
        checks.extend(consistency(k))
        q = verify(k)
        print(
            k,
            len(q),
            min(r["low"] for r in q),
            max(r["high"] for r in q),
            min(r["HN"] for r in q),
            min(r["HLN"] for r in q),
            flush=True,
        )
        rows.extend(q)
    save(OUT / "verify42.csv", rows)
    save(OUT / "derivatives42.csv", checks)
