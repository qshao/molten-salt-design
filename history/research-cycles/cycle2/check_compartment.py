"""Independent interval verification of fixed-shell support function bounds.

No fitting or optimization. All inputs defining the drives are recomputed
with rational compositions, inherited constants and interval arithmetic.
"""

from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, groupby
from math import comb
from mpmath import iv
from context41 import R, OUT, save, read
from verify_branch import (
    A,
    B,
    U,
    T,
    K,
    CUT,
    num,
    drive,
    fusion,
    unit,
    Jet,
    thermal,
    D,
    k,
    C,
)
from surfaces import empirical

iv.dps = 36


@lru_cache(None)
def pure(name, x, t, i):
    if name == "study38":
        return drive(x, unit(i), t, K[i])
    if name == "drop_overlap":
        # Study 38 minus the original term with identical occupancy at A and B.
        from verify_branch import V

        v = Jet(V)
        for j, u in enumerate(x):
            v *= ((Jet(num(u), num((i == j) - u)) * (-12)).exp() * (-1)) + 1
        m = (v + 1).log() * (-num(R) * num(t) / 6)
        return drive(x, unit(i), t, K[i]) - m.x - m.d
    y = [Jet(num(u), num((i == j) - u)) for j, u in enumerate(x)]
    g = sum(v * v.log() for v in y) * num(t) * num(R)
    for a, b in combinations(range(3), 2):
        u = (y[a] + y[b] * (-1) + 1) * num(F(1, 2))
        if name == "pair38":
            q = u * (num(k[a]) - num(k[b])) + num(k[b])
            part = q.inv() * (num(k[a]) * num(k[b]) * (num(D[a]) - num(D[b])) ** 2 / 12)
            part += u * (num(C[a, b]) - num(C[b, a])) + num(C[b, a]) + thermal(t)[a, b]
        else:
            assert name == "SP"
            h, s = empirical(K[a] + K[b], "F")
            coeff = [num(a0) - num(t) * num(b0) for a0, b0 in zip(h, s)]
            part = u * (u * coeff[2] + coeff[1]) + coeff[0]
        g += y[a] * y[b] * part
    return g.x + g.d + fusion(t)[i]


@lru_cache(None)
def score(name, phase):
    if phase in CUT:
        i, j, p, c = CUT[phase]
        y = tuple(c * v + (1 - c) * w for v, w in zip(unit(i), unit(j)))
    else:
        y = unit(K.index(phase))
        p = c = 0

    def normalized(x, t):
        return (
            6
            * (sum(num(v) * pure(name, x, t, i) for i, v in enumerate(y)) - num(c) * p)
            / (num(R) * num(t))
        )

    return normalized(A, U) - normalized(B, T), y


@lru_cache(None)
def terms(n, phase):
    _, y = score("study38", phase)
    rows = []
    for i in range(1, n - 1):
        for j in range(1, n - i):
            power = (i, j, n - i - j)

            def point(x):
                v = F(comb(n, i) * comb(n - i, j))
                d = F(-n)
                for u, l, z in zip(x, power, y):
                    v *= u**l
                    d += z * l / u
                return num(v), num(d)

            rows.append((*point(A), *point(B)))
    return rows


def nonneg(*vals):
    return max([iv.mpf(0)] + [v.b for v in vals])


@lru_cache(None)
def parts(n, cap, H, phase):
    h = iv.exp(-num(H) / num(R) * num(1 / U - 1 / T))
    return [(p * num(cap), u, r * num(cap), v, h) for p, u, r, v in terms(n, phase)]


def upper(a, b, h):
    return nonneg(a + b, a + h * b, h * a + b)


def check(group):
    z = group[0]
    n, cap, H, phase = int(z["n"]), F(z["cap"]), int(z["H"]), z["phase"]
    raw = parts(n, cap, H, phase)
    lo = num(F(group[0]["lo"]))
    hi = num(F(group[-1]["hi"]))
    assert lo > 0 and lo < hi
    if phase == "N":
        assert 1 - lo > sum(upper(-p, q * lo, h) for p, u, q, v, h in raw)
        assert hi - 1 > sum(upper(p, -q * hi, h) for p, u, q, v, h in raw)
    best = -1.0e30
    for i, r in enumerate(group):
        if i:
            assert group[i - 1]["hi"] == r["lo"]
        a, b, c, M = map(lambda k: num(F(r[k])), ("lo", "hi", "c", "bound"))
        assert a < b
        mid = (a + b) / 2
        for q in (a, b):
            val = iv.ln(mid) + (q - mid) / mid - M
            residual = val + c * (1 - q)
            residual += sum(
                upper(p * (val + c + dd), -q * r1 * (c + ee), h)
                for p, dd, r1, ee, h in raw
            )
            assert residual < 0, (z, residual)
        best = max(best, F(r["bound"]))
    return phase, best


def run():
    groups = read(OUT / "shell_joint_proof.csv")
    results = []
    for key, items in groupby(groups, key=lambda r: (r["n"], r["cap"], r["H"])):
        blocks = [list(g) for k, g in groupby(items, key=lambda r: r["phase"])]
        assert len(blocks) == 5
        assert all(
            (g[0]["lo"], g[-1]["hi"]) == (blocks[0][0]["lo"], blocks[0][-1]["hi"])
            for g in blocks
        )
        ub = dict(check(b) for b in blocks)
        assert set(ub) == {"N", "K", "C", "NK", "KC"}
        for name in ("pair38", "SP", "drop_overlap", "study38"):
            g = {
                phase: (score(name, phase)[0] - num(bound)) * num(R) * num(T) / 6
                for phase, bound in ub.items()
            }
            low = {k: float(v.a) - 1e-7 for k, v in g.items()}
            results.append(
                dict(
                    n=key[0],
                    cap=key[1],
                    H=key[2],
                    model=name,
                    **low,
                    min_Jmol=min(low.values()),
                    excluded=int(min(low.values()) > 0),
                )
            )
        print(key, round(results[-1]["min_Jmol"]), flush=True)
        parts.cache_clear()
    ref = read(OUT / "shell_joint.csv")
    assert len(ref) == len(results)
    for a, b in zip(ref, results):
        assert (
            a["model"] == b["model"] and abs(float(a["energy"]) - b["min_Jmol"]) < 1e-5
        )
    save(OUT / "shell_joint_verified.csv", results)


if __name__ == "__main__":
    run()
