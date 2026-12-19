"""Independent variational and branch checks for the annealed cation star model."""

from multiprocessing import Pool
from itertools import product
import numpy as np
from scipy.linalg import null_space, eigvalsh
from base import R, TB, TE, save, read
from bridge import Star
from binary import Binary


def construct(row):
    f = Star(
        plan=row["plan"],
        n=int(row["n"]),
        elastic=float(row["elastic"]),
        scheme=row["scheme"],
        ratio=float(row["ratio"]),
        bias=row["bias"],
    )
    return f, np.array([float(row[k]) for k in ("E", "h", "J")])


def stability(f, x, t, par, v):
    """Hessian on the constraint subspace, scaled by the vertex Fisher metric.

    Construct primal KL and incidence constraints independently of the message
    stationarity test. The edge subtraction in Bethe entropy is negative.
    """
    y = v[-5:]
    aux = f.prepare(x, t, par)
    w, l, q, a, enthalpy, add, k, ref, xx = aux
    res, prob, logz, terms, r, qc = f.calc(y, aux, True)
    edge = xx[:, None] * f.zs[:, None] * r
    cost = prob @ (np.log(prob / w[f.block]) - a)
    u = np.column_stack([y[1::2], y[1::2] * 0, y[2::2]])
    B = [np.vstack([f.count[j] * f.ind for j in range(2)])]
    F = [prob]
    A = [np.eye(len(w))[f.block].T]
    gradients = [np.log(prob / w[f.block]) - a + 1]
    logb = np.log(r) - u
    for i, d, frac, occ, logg, eps in f.groups:
        log = logg - k * eps + occ @ logb[i]
        p = np.exp(log - log.max())
        p /= p.sum()
        m = frac * xx[i] * p
        cost += m @ (np.log(p) - logg + k * eps)
        gradients.append(np.log(p) - logg + k * eps + 1)
        F.append(m)
        A.append(np.ones((1, len(m))))
        C = np.zeros((6, len(m)))
        C[3 * i : 3 * i + 3] = occ.T
        B.append(C)
    # Cation star degeneracies cancel the edge label counts, including ln(d!).
    cost -= np.sum(edge * np.log(r)) + ref
    assert abs(cost * R * t + add[0] - v[0]) < 2e-5
    from scipy.linalg import block_diag

    sq = np.sqrt(np.concatenate(F))
    P = np.column_stack([B[0], np.zeros((6, len(sq) - len(prob)))])
    C = np.column_stack([B[0], *[-b for b in B[1:]]])
    Z = null_space(np.vstack([block_diag(*A), C]) * sq, rcond=1e-12)
    gradient = np.concatenate(gradients) - P.T @ (np.log(r).ravel() + 1)
    err = max(abs(Z.T @ (gradient * sq)))
    assert err < 3e-7, err
    D = (P * sq) @ Z / np.sqrt(edge.ravel())[:, None]
    margin = 1 - eigvalsh(D @ D.T)[-1]
    return margin, err


def diagnose(row):
    m, par = construct(row)
    f = Binary(m, par)
    nm = (
        row["plan"]
        + "_"
        + row["scheme"]
        + "_"
        + row["n"]
        + "_"
        + row["ratio"][:4]
        + "_"
        + row["elastic"]
    )
    out = []
    samples = np.r_[0.005, 0.03, 0.1, 0.2, 0.35, 0.45, 0.50, 0.55, 0.65, 0.8, 0.9, 0.97, 0.995]
    for x, t in product(samples, [TE, TB, 850.0, 950.0, 1050.0, 1176.0, 1360.0, 1500.0]):
        v = f(x, t)
        margin, err = stability(m, x, t, par, v)
        roots = []
        for a in [0.0, -0.2, -0.65, 1.2]:
            r = m.evaluate(x, t, par, m.start(x, t, par, a), full=False, strict=False)
            if r is not None and all(abs(r[2] - y[2]) > 1e-6 for y in roots):
                roots.append(r)
        lower = min([0.0, *[r[0] - v[0] for r in roots]])
        out.append(
            [
                nm,
                x,
                t,
                v[0],
                v[1],
                v[2],
                v[4] + R * t / (x * (1 - x)),
                v[5],
                v[6],
                margin,
                err,
                len(roots),
                lower,
            ]
        )
    return out


def run():
    cases = [
        r
        for r in read("bridge_screen")
        if r["status"] == "ok"
        and r["plan"] in ["compact", "planar"]
        and r["bias"] == "flat"
        and (
            r["ratio"] == "1.0"
            or (r["plan"] == "planar" and float(r["ratio"]) > 1.0 and r["scheme"] == "soft")
        )
    ]
    with Pool(6) as pool:
        rows = [r for batch in pool.map(diagnose, cases) for r in batch]
    save(
        "stationary",
        "name x T g H Cp curvature moment active tangent_margin stationarity roots lower_G",
        rows,
    )
    v = np.array([r[1:] for r in rows])
    print(len(rows), v.min(axis=0), v.max(axis=0))


if __name__ == "__main__":
    run()
