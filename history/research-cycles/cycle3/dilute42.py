"""Resolve a pair network at extreme dilution with multiprecision arithmetic.

Solve mass action in log(P_ij/(x_i*x_j)) for all six directed cell types.
This bypasses subtraction of near-equal margins in P_ii.
"""

from mpmath import mp as m
from itertools import combinations
import numpy as np
from context42 import R, OUT, save
from network42 import NET, INPUTS

m.dps = 49


def aux(x, t, kind, tri):
    rt = m.mpf(R) * t
    J = list(combinations(range(3), 2))
    abc = []
    for i, j in J:
        p = "LNK"[i] + "LNK"[j]
        a, b, c = [list(map(m.mpf, v)) for v in INPUTS[p]]
        if kind == "thermal" and p == "LK":
            T = m.mpf(627.15)
            e = (b[0] + c[0] + T * (b[1] + c[1])) / 2
            o = (b[0] - c[0] + T * (b[1] - c[1])) / 2
            b, c = [e, o / T], [e, -o / T]
        elif kind == "thermal":
            a = [v + (w + u) / 4 for v, w, u in zip(a, b, c)]
            b = c = [0, 0]
        abc.append(
            (
                a[0] + t * a[1] - (2900 * x[0] if tri and p == "NK" else 0),
                b[0] + t * b[1],
                c[0] + t * c[1],
            )
        )

    def eq(*q, final=False):
        y = [u * u * m.exp(v) for u, v in zip(x, q)]
        v = [x[i] * x[j] * m.exp(a) for (i, j), a in zip(J, q[3:])]
        e = [m.log(z / (u * u)) for z, u in zip(y, x)]
        l = [m.log(z / (x[i] * x[j])) * 2 for z, (i, j) in zip(v, J)]
        a = y[:]
        g = sum(z * h for z, h in zip(y, e)) + sum(z * h for z, h in zip(v, l))
        for k, ((i, j), (b, c, d)) in enumerate(zip(J, abc)):
            den = y[i] + y[j] + 2 * v[k]
            h = (c * y[i] + d * y[j]) / den
            a[i] += v[k]
            a[j] += v[k]
            e[i] += v[k] * (c - h) / (rt * den)
            e[j] += v[k] * (d - h) / (rt * den)
            l[k] += (b + h - 2 * v[k] * h / den) / rt
            g += v[k] * (b + h) / rt
        if final:
            if tri:
                e[0] -= 2900 * v[2] / rt
            return np.array([float(3 * rt * (r + g - m.fdot(e, x))) for r in e])
        return [a[i] / x[i] - 1 for i in range(3)] + [
            l[k] - e[i] - e[j] for k, (i, j) in enumerate(J)
        ]

    sol = m.findroot(eq, [0] * 6, tol=m.mpf("1e-40"), maxsteps=32)
    assert max(map(abs, eq(*sol))) < m.mpf("1e-37")
    return eq(*sol, final=True)


def main():
    out = []
    for n in ["full1", "thermal1"]:
        law = NET[n]
        for s in ["LN", "LK", "NK"]:
            js = ["LNK".index(i) for i in s]
            for t in [520, 1100]:
                x = np.array([0.45, 0.55])
                mu = law.state(s, "Cl", x, t).mu(x)
                for k in [4, 7, 9, 14, 20]:
                    eps = m.mpf(10) ** (-k)
                    y = [eps] * 3
                    for i, v in zip(js, [".45", ".55"]):
                        y[i] = m.mpf(v) * (1 - eps)
                    full = aux(y, t, law.kind, law.tri)
                    err = max(abs(full[js] - mu))
                    assert err < 1.0e-5 + 2.0e4 * float(eps)
                    z = np.array(y, dtype=float)
                    condition = compare = ""
                    if k <= 9:
                        try:
                            a, _, r, V = law.solve("LNK", z, t)
                            condition = np.linalg.cond(V)
                            compare = max(abs(a.mu(z) - full))
                            if k <= 7:
                                assert compare < 0.005
                        except (AssertionError, ArithmeticError, np.linalg.LinAlgError):
                            if k <= 7:
                                raise
                            condition = "failed"
                    out.append(
                        dict(
                            name=n,
                            pair=s,
                            T=t,
                            log10=-k,
                            gap=err,
                            cond=condition,
                            delta=compare,
                        )
                    )
    save(OUT / "dilution.csv", out)
    print(
        len(out),
        max(q["gap"] for q in out if q["log10"] == -9),
        sum(q["cond"] == "failed" for q in out),
    )


if __name__ == "__main__":
    main()
