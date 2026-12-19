"""Finite thermodynamic witnesses for arbitrary fixed convex mixtures.
The dual variables multiply necessary conditions only. No liquid is optimized.
"""

from dataclasses import replace
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog, brentq
from scipy.special import xlogy
from base29 import R, save
from nodes29 import NETS
from controls29 import REFS
from quantum28 import tests
from vapor_limit import cases
from pathscores import MAIN, batch, N, CENTER
from plane28 import plane, standard
from vapor28 import T, U, feed, infer, pure
from competition import branch, redlich, conf
from symbolic28 import NETS as TREES
from separate28 import Y
from portion28 import EXACT
from bench import topology
from quaternary import lever

ORIGINAL = dict(tests()) | {
    k: replace(MAIN, response=k) for k in cases() if k not in ("off", MAIN.response)
}
NEW = {k: q for k, q in NETS.items() if k != "fixed"}
TREE = {k: q for k, q in TREES.items() if k not in ("trace", "plus1_1")}
FAMILY = ORIGINAL | NEW | TREE
assert len(ORIGINAL) == 44 and len(FAMILY) == 68
REFS_SOLID = [
    ("SP", "carry"),
    ("SP", "PS"),
    ("SP", "PSsplit"),
    ("SP", "MP25"),
    ("SP", "fixed"),
    ("SP", "D_parallel"),
    ("D", "D_match"),
    ("D", "D"),
    ("D", "b"),
    ("D", "NK"),
    ("SP", "D"),
]
FEEDS = np.vstack([feed(np.array([0.01, 0.03, 0.05, 0.10])), EXACT])


def library():
    # Include all trial liquids, regardless of equilibrium or stability.
    grid = np.array(
        [
            [l, n, 1 - l - n - c, c]
            for l in np.arange(0.28, 0.581, 0.04)
            for n in [0.015, 0.04, 0.06, 0.085, 0.12, 0.16]
            for c in np.arange(0.08, 0.501, 0.04)
            if l + n + c < 0.99
        ]
    )
    return np.vstack([Y, grid])


def support(c, t, ss="solution"):
    mu, A, _, spill = plane(c, t)
    if ss == "none":
        mu[1:3] = 0.0
        A[1:3] = np.eye(4)[1:3]
        spill = mu[3]
    elif ss == "absent":
        # Sensitivity to suppressing formation of the Li-Cs line compound.
        def rich(f):
            return f + branch(mu[2] - f, t, "Cs")[1]

        mu[3] = brentq(rich, -2000.0, 0.0)
        y = branch(mu[2] - mu[3], t, "Cs")[0]
        A[3] = [0.0, 0.0, y, 1 - y]
        spill = mu[3] + branch(mu[2] - mu[3], t, "K")[1]
    elif ss == "joint":
        # Replace K terminal by the K-rich branch after Na equilibration.
        def surplus(v):
            return mu[3] + branch(v - mu[3], t, "K")[1]

        v = brentq(surplus, -1200.0, 0.0, xtol=1e-10)
        y = branch(v - mu[3], t, "K")[0]
        # exp(mu_K/RT)+exp((mu_N-24770)/RT)=exp(v/RT)
        a = np.exp((mu[1] - 24770.0) / (R * t))
        mu[2] = R * t * np.log(np.exp(v / (R * t)) - a)
        z = a * np.exp(-v / (R * t))
        assert 0 < z < 0.5
        A[2] = [0, y * z, y * (1 - z), 1 - y]
        spill = mu[3] + branch(v - mu[3], t, "Cs")[1]
    else:
        assert ss == "solution"
    if ss != "none":
        # Rule out an interior K-Cs solid below the plane in the skipped interval.
        # |g'| <= RT log(99)+11300+50000+|muK_eff-muC| since
        # |y**2 (3-4y)|<=1. End intervals use convex branches.
        k_eff = v if ss == "joint" else mu[2]
        yy = np.linspace(0.45, 0.99, 541)
        g = R * t * conf(yy) + redlich(yy) - k_eff * yy - mu[3] * (1 - yy)
        lip = R * t * np.log(99) + 61300 + abs(k_eff - mu[3])
        assert min(g) > 0.0005 * lip
    b = np.linalg.solve(A.T, FEEDS.T).T
    assert b.min() > 0 and spill < 0
    return standard(c, t) - mu, A, b, spill


def scenario(x, t):
    """One common additive impact matrix for the 441 archived paths."""
    c = batch(MAIN, "LNKC")
    mu = c.model.build(np.tile(feed(U), (N, 1))).partials(np.full(N, T))[0, :, -1]
    v = []
    for u in np.array_split(x, max(1, len(x) // 50)):
        # shape (n,441,4)
        y = np.broadcast_to(u[:, None], (len(u), N, 4))
        h = c.model.build(y).bulk(np.full(y.shape[:-1], t))[0]
        v.append(h - h[:, CENTER, None])
    return np.vstack(v), mu - mu[CENTER]


@lru_cache(None)
def inputs():
    x = library()
    names = list(FAMILY) + list(REFS)
    models = [q.crust("LNKC").model for q in (FAMILY | REFS).values()]
    M = np.array([m.build(feed(U)).partials(T)[0, -1] for m in models])
    w = [m.build(x) for m in models]
    return x, names, M, w


def matrix(t):
    x, names, M, w = inputs()
    ref = MAIN.crust("LNKC")
    off = support(ref, t)[0]
    v = x @ off + R * t * xlogy(x, x).sum(axis=1)
    D = np.column_stack([b.bulk(t)[0] for b in w]) + v[:, None]
    delta, eps = scenario(x, t)
    return x, names, D, M, delta, eps, off


def dual(D, M, delta, eps, limit):
    # min max_m E[D_m]-a(M_m-L) + max_s E[delta_s]-a eps_s
    # sparse separation by adding any violating columns on demand.
    n = len(D)
    w = np.r_[np.zeros(n + 1), 1, 1]
    eq = np.r_[np.ones(n), 0, 0, 0][None, :]
    im = {0}
    js = {CENTER}
    for _ in range(100):
        i, j = sorted(im), sorted(js)
        A = np.vstack(
            (
                np.c_[D[:, i].T, limit - M[i], -np.ones(len(i)), np.zeros(len(i))],
                np.c_[delta[:, j].T, -eps[j], np.zeros(len(j)), -np.ones(len(j))],
            )
        )
        sol = linprog(
            w,
            A,
            np.zeros(len(A)),
            eq,
            [1.0],
            bounds=[(0, None)] * (n + 1) + [(None, None)] * 2,
            method="highs",
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        alpha = np.maximum(sol.x[:n], 0.0)
        alpha[alpha < 1e-10] = 0
        alpha /= alpha.sum()
        a = max(sol.x[n], 0.0)
        f = alpha @ D - a * (M - limit)
        g = alpha @ delta - a * eps
        if f.max() + g.max() < sol.fun + 1e-5:
            return alpha, a
        im.add(f.argmax())
        js.add(g.argmax())
    raise ArithmeticError("separation")


def check(d, m, delta, eps, alpha, a, limit, external=None):
    v = alpha @ d - a * (m - limit)
    u = alpha @ delta - a * eps
    j = u.argmax()
    b = v + u[j]
    if external is not None:
        b = np.r_[b, alpha @ external[0] - a * (external[1] - limit)]
    return b, j


def panel(mat, lab):
    x, names, d, m, delta, eps, off = mat
    if lab == "all":
        return d, m, delta, eps, names
    n = {"original": 44, "network": 49, "trees": 68, "single": 1}[lab]
    return d[:, :n], m[:n], delta, eps, names[:n]


def solve(t, mat, lab):
    x, names, _, _, _, _, off = mat
    d, m, de, ep, labels = panel(mat, lab)
    L = infer(0.538)[2]
    alpha, a = dual(d, m, de, ep, L)
    return alpha, a


def bound(mat, lab, alpha, a, shift=0.0, limit=None):
    x, names, _, _, _, _, off = mat
    d, m, de, ep, labels = panel(mat, lab)
    if limit is None:
        limit = infer(0.538)[2]
    b, j = check(
        d[:, :68],
        m[:68],
        de,
        ep,
        alpha,
        a,
        limit,
        (d[:, 68:], m[68:]) if lab == "all" else None,
    )
    i = b.argmax()
    return b.max() + shift, labels[i], j if i < 68 else -1


def solidcases(t):
    out = []
    for ref, mid in REFS_SOLID:
        tr = replace(MAIN, reference=ref, middle=mid)
        c = tr.crust("LNKC")
        for ss in ("solution", "joint", "none"):
            q, A, B, s = support(c, t, ss)
            out.append((ref, mid, ss, q, A, B, s))
        if mid in ("carry", "D") and (ref == "D" or mid == "carry"):
            out.append((ref, mid, "absent", *support(c, t, "absent")))
    return out


def main():
    rows = []
    weights = []
    stress = []
    gas = []
    table = []
    vertex = []
    for t in (640.0, 645.0, 651.75, 658.4, 659.15, 661.55, 663.3):
        print("T", t, flush=True)
        mat = matrix(t)
        x, labels, d, m, de, ep, off = mat
        for j, name in enumerate(labels):
            vertex.append([t, name, d[0, j], m[j], d[:, j].min()])
        for lab in ("single", "original", "network", "trees", "all"):
            if lab == "single":
                alpha = np.zeros(len(x))
                alpha[(d[:, 0] + de.max(axis=1)).argmin()] = 1.0
                a = 0.0
            else:
                alpha, a = solve(t, mat, lab)
            b, key, j = bound(mat, lab, alpha, a)
            simple = bound(mat, lab, np.r_[1.0, np.zeros(len(x) - 1)], 0.08)[0]
            y = alpha @ x
            rows.append(
                [
                    lab,
                    t,
                    len(x),
                    simple,
                    a,
                    b,
                    key,
                    j,
                    *y,
                    -b / (2 * y[-1]),
                    -b / a if a > 0 else "",
                ]
            )
            for i in np.flatnonzero(alpha):
                weights.append([lab, t, i, alpha[i], *x[i]])
            if t not in (651.75, 659.15, 661.55):
                continue
            for pr, n in [
                ("piecewise", 2),
                ("piecewise", 0),
                ("piecewise", 1),
                ("first", 2),
                ("thesis", 0),
            ]:
                L = infer(0.538, pr, n)[2]
                z = bound(mat, lab, alpha, a, limit=L)[0]
                value = ""
                if a > 0:
                    p, q = pure(T, pr)
                    act = U * np.exp((L - z / a) / (R * T))
                    value = p * act + n * q * act**2
                gas.append([lab, t, pr, n, L, z, value])
            for ref, mid, ss, q, A, B, s in solidcases(t):
                shift = y @ (q - off)
                idx = np.flatnonzero(alpha)
                decrease = np.linalg.solve(A.T, x[idx].T).T
                means = np.min(B[:, None, :] / np.maximum(decrease, 1.0e-100), axis=-1)
                lam = min(1.0, means.min())
                stress.append([lab, t, ref, mid, ss, B.min(), s, lam, shift, b + shift])
    for ref, mid in REFS_SOLID:
        q = replace(MAIN, middle=mid, reference=ref)
        c = q.crust("LNKC")
        pair = topology(q.crust("LC").edge)
        for ss in ("solution", "joint", "none"):
            status, z, v = lever(replace(c, ss=ss), FEEDS)
            if status == "ok":
                g = support(c, z["t"], ss)[0]
                gap = (
                    z["x"] @ g
                    + R * z["t"] * xlogy(z["x"], z["x"]).sum()
                    + c.model.build(z["x"]).bulk(z["t"])[0]
                )
                assert abs(gap) < 1.0e-4
            table.append(
                [
                    ref,
                    mid,
                    ss,
                    status,
                    z["t"] if z else "",
                    *pair[1][1:4],
                    *pair[0][1:4],
                ]
            )
    save(
        "separation",
        "panel T points original_a08 a upper limiting id Li Na K Cs compound_shift mu_relax",
        rows,
    )
    save("weights", "panel T id weight Li Na K Cs", weights)
    save(
        "solid_stress",
        "panel T ref middle solids min_amount competing liquid_allowed shift upper",
        stress,
    )
    save("gas_stress", "panel T gas n M upper P_needed", gas)
    save(
        "endpoints",
        "ref middle solids status onset xLi_C T_C type_C xLi_L T_L type_L",
        table,
    )
    save("vertices", "T model D_at_Y mu min_D", vertex)


if __name__ == "__main__":
    main()
