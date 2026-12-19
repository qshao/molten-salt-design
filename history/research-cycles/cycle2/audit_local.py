"""Test split labels, permutation, faces and thermal response at held probes."""

from itertools import combinations
from context41 import R, OUT, ORDER, save
from validate import check
from environments import catalog, caloric
from surfaces import Model
import numpy as np


def split(m, s, a, x, t, j):
    q = m.state(s, a, x, t)
    S = s + s[j]
    y = np.append(x, x[j] * 0.37)
    y[j] *= 0.63
    u = m.state(S, a, y, t)
    P = np.vstack([np.eye(len(x)), np.eye(len(x))[j]])
    return [
        abs(q.g - u.g),
        max(abs(u.mu(y) - P @ q.mu(x))),
        abs(q.enthalpy - u.enthalpy),
        abs(q.cp - u.cp),
    ]


def relabel(m, s, a, x, t):
    q = m.state(s, a, x, t)
    k = np.arange(len(x))[::-1]
    y = x[k]
    z = m.state(s[::-1], a, y, t)
    return [
        abs(q.g - z.g),
        max(abs(z.mu(y) - q.mu(x)[k])),
        abs(q.enthalpy - z.enthalpy),
        abs(q.cp - z.cp),
    ]


def face(m, s, a, x, t, j):
    big = m.state(s, a, x, t)
    mask = np.arange(len(x)) != j
    S = s[:j] + s[j + 1 :]
    y = x[mask]
    q = m.state(S, a, y, t)
    return [
        abs(q.g - big.g),
        max(abs(big.mu(x)[mask] - q.mu(y))),
        abs(q.enthalpy - big.enthalpy),
        abs(q.cp - big.cp),
    ]


def clone_limit():
    """Explicit identical-column limit including extra triples.

    The material definitions identify the two copies of K. To check the
    entropy term independently, include the fictitious triple analytically.
    """
    from context41 import C1, matrices

    cases = []
    for s in ("LK", "NK", "LR", "NR", "NC", "LC"):
        for a in ("F", "Cl"):
            for t in (714.15, 904.15, 1100.0):
                for first in (0.21, 0.40, 0.50):
                    x = np.array([first, (1 - first) / 2, (1 - first) / 2])
                    c = matrices(C1, s, a)[1, 0]
                    # replace a single second label by two identical copies
                    block = -2 * x[0] * x[1] * x[2] * c
                    occ = np.prod(-np.expm1(-12 * x))
                    overlap = -R * t * np.log1p(6 * occ) / 6
                    # Any signed or log-count correction has |Phi|<=1, but
                    # for equal middle and last components q21 vanishes.
                    # A sharper upper bound uses every implemented node.
                    from context41 import correction

                    fun = correction.__globals__["node"]
                    codes = ["none", "q21", "q20", "m10", "b5", "b7"]
                    inc = [R * t * fun(x, k)[0] for k in codes]
                    cases.append(
                        dict(
                            s=s,
                            a=a,
                            T=t,
                            first=first,
                            delta_block=block,
                            delta_overlap=overlap,
                            worst=min(inc) + block + overlap,
                            nearest=max(inc) + block + overlap,
                        )
                    )
    save(OUT / "clone_limit.csv", cases)
    return cases


def run():
    rng = np.random.default_rng(7289)
    rows = []
    for name, m in catalog().items():
        errors = []
        stat = []
        for a in ("F", "Cl"):
            for n in [2, 3, 4, 5]:
                for ids in combinations(ORDER, n):
                    s = "".join(ids)
                    j = int(rng.integers(n))
                    t = rng.uniform(470, 1490)
                    x = rng.dirichlet(np.full(n, 1.5))
                    q = check(len(stat), s, a, x, t, name, m, rng)
                    stat.append(
                        [
                            q[k]
                            for k in (
                                "grad",
                                "euler",
                                "gd",
                                "projected_H",
                                "enthalpy",
                                "Cp",
                            )
                        ]
                    )
                    p = split(m, s, a, x, t, j)
                    z = relabel(m, s, a, x, t)
                    y = x.copy()
                    y[j] = 0
                    y /= y.sum()
                    f = face(m, s, a, y, t, j)
                    err = 0.0
                    if n == 2:
                        v = m.state(s, a, x, t)
                        b = Model().state(s, a, x, t)
                        err = max(abs(v.mu(x) - b.mu(x)))
                    df, dd = caloric(lambda T: m.part(s, a, x, T, False), t, 12, 0.003)
                    d1, d2 = caloric(lambda T: m.part(s, a, x, T, False), t)
                    errors.append([*p, *z, *f, err, t * abs(d1 - df), t * abs(d2 - dd)])
        results = np.r_[np.max(stat, axis=0), np.max(errors, axis=0)]
        names = ["gradient", "euler", "gibbs_duhem", "Hessian", "enthalpy", "Cp"]
        names += [
            v + "_" + w
            for v in ("split", "reorder", "zero")
            for w in ("G", "mu", "H", "Cp")
        ]
        names += ["binary", "H_contour", "Cp_contour"]
        assert len(names) == len(results)
        assert np.max(results[10:]) < 2.0e-5
        if name not in ("label", "no_det"):
            assert np.max(results[6:10]) < 2.0e-5
        print(name, len(stat), np.max(results), np.max(results[6:10]), flush=True)
        rows.append(dict(model=name, n=len(stat), **dict(zip(names, results))))
    save(OUT / "local_checks.csv", rows)
    clone_limit()


if __name__ == "__main__":
    run()
