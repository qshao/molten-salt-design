"""Continuous five-cation stability certificates for elastic compatibility.

Composition is subdivided in simplexes. The correction Hessian is at most
quadratic in composition. Enclose it with the Bernstein coefficients in
each simplex, retaining correlations between its terms.
"""

from functools import lru_cache
import numpy as np
import multiprocessing as mp
import os

from ladder35 import R, ANIONS, save
from rubidium36 import state_args
from orientation36 import center
from compatible36 import Compatible, ASSUME, REF, matrices
from certificate36 import rays, certify

ORDER = "LNKRC"
C1 = Compatible(n=1)
C3 = Compatible(n=3)
TERMS = [REF, ASSUME, C1, C3]
RAYS = list(rays(5))


def thermal(a, t0, t1):
    d, k, eta, w, parts, chi = state_args(ORDER, a, "S")
    low = 1 / (R * t1)
    high = 1 / (R * t0)

    def mat(b):
        g, h, _ = map(sum, zip(*[center(1 / (R * b), *v) for v in parts]))
        return (w + g) * b + chi, w + h

    y0 = mat(low)[0]
    y1 = mat(high)[0]
    mid, h = mat(0.5 * (low + high))
    lo = np.minimum(y0, y1)
    hi = mid + abs(h) * 0.5 * (high - low)
    assert np.min(hi - np.maximum(y0, y1)) > -1.0e-10
    return lo, hi, low, high, k, d, eta


def cap(P):
    n = P.shape[1]
    # Maximum x_i and x_i+x_j on P. Use only upper constraints.
    upper = P.max(0)
    center = P.mean(0)
    balanced = 1 / np.sqrt(center)
    w = [np.ones(n), balanced / np.sqrt(np.max(P @ (balanced**2)))]
    for i in range(n):
        for k in (0.55, 0.88):
            v = np.full(n, 1 - k)
            v[i] += k / upper[i]
            w.append(np.sqrt(v))
    return np.array(w)


@lru_cache(None)
def indices(n):
    i, j = np.triu_indices(n)
    return i, j


def correction(P, A, n):
    # Hessian of sum x_j A_ij[(1-p)x_i^3 + p x_i^2], p=1/n.
    # Polarize affine pieces using sum x=1.
    p = 1 / n if n else 0.0
    i, j = indices(P.shape[0])
    x, y = P[i], P[j]
    m = 0.5 * (x + y)
    c = 3 * (1 - p) * x * y + 2 * p * m
    w = c[:, :, None] * A
    diagonal = 3 * (1 - p) * (x * (y @ A.T) + y * (x @ A.T)) + 2 * p * (m @ A.T)
    return w + w.transpose(0, 2, 1) + np.eye(A.shape[0]) * diagonal[:, :, None]


def box(P, a, t0, t1, law, rel, stuff, deriv, signed=None):
    lo, hi, b0, b1, k, d, eta = stuff
    q = P @ k
    inv = 1 / q
    rad = P @ (k * d) * inv
    # For each composition vertex, the product v.k(D-r) is affine in r.
    r = np.array([rad.min(), rad.max()])
    f = k * (d - r[:, None])
    h = correction(P, deriv, law.n)
    odd = 0. if signed is None else correction(P, signed, 1)
    lower = np.minimum(b0 * h, b1 * h) + odd
    upper = np.maximum(b0 * h, b1 * h) + odd
    w = cap(P)
    # Fast coarse screen. If a single entrywise enclosure fails, retain
    # the matrix correlations across all control points of the simplex.
    atlow = lo + lower.min(0)
    athigh = hi + upper.max(0)
    margin = np.inf
    calls = 0
    for mask, V in RAYS:
        side = V.max(0) > 0
        eq = side[:, None] == side[None, :]
        B = V @ np.where(eq, atlow, athigh) @ V.T
        z = V @ f.T
        radial = eta * b1 * inv.max() * z.T[:, :, None] * z.T[:, None, :]
        W = w @ abs(V.T)
        add = (1 - rel) * W[:, :, None] * W[:, None, :]
        quick = B - radial
        test = (quick[:, None, :, :] + add[None, :, :, :]).min((2, 3)).max(1)
        if test.min() > 1.0e-7:
            margin = min(margin, test.min())
            continue
        same = V @ np.where(eq, lo, hi) @ V.T
        # For the extra polynomial, use each beta endpoint without
        # changing signs component by component.
        ext = V @ h @ V.T
        change = 0. if signed is None else V @ odd @ V.T
        ext = np.concatenate([b0 * ext + change, b1 * ext + change])
        for p in range(2):
            if test[p] > 1.0e-7:
                margin = min(margin, test[p])
                continue
            Q = same + ext - radial[p]
            vals = (Q[:, None, :, :] + add[None, :, :, :]).min((2, 3))
            best = vals.max(1)
            margin = min(margin, np.min(best[best > 1.0e-7], initial=np.inf))
            for j in np.flatnonzero(best <= 1.0e-7):
                ok = False
                for wi in np.argsort(-vals[j]):
                    proof, c = certify(Q[j] + add[wi])
                    calls += c
                    if proof > 0:
                        margin = min(margin, proof)
                        ok = True
                        break
                if not ok:
                    return False, mask, 0.0, calls
    return True, 0, margin, calls


def divide(P, deriv, d, k):
    # Prefer resolving long edges with the largest radius or mismatch span.
    B = np.max(deriv + deriv.T, axis=0)
    size = np.linalg.norm(
        (P[:, None, :] - P[None, :, :]) * (1 + B / (B.max() + 1)), axis=-1
    )
    i, j = np.unravel_index(size.argmax(), size.shape)
    mid = 0.5 * (P[i] + P[j])
    for u in (i, j):
        q = P.copy()
        q[u] = mid
        yield q


def band(law, a, t0, t1, rel, depth=22, max_boxes=6000, signed=None):
    data = thermal(a, t0, t1)
    deriv = matrices(law, ORDER, a)
    todo = [(0, np.eye(5))]
    boxes = calls = 0
    margin = np.inf
    level = 0
    while todo:
        dist, P = todo.pop()
        level = max(level, dist)
        ok, mask, m, h = box(P, a, t0, t1, law, rel, data, deriv, signed)
        calls += h
        boxes += 1
        if not ok:
            if dist >= depth or boxes > max_boxes:
                return False, 0.0, level, boxes, calls, mask
            todo.extend((dist + 1, q) for q in divide(P, deriv, data[5], data[4]))
        else:
            margin = min(margin, m)
    return True, margin, level, boxes, calls, 0


def one(task):
    law, a, t0, t1, rel = task
    return [law.key, a, t0, t1, rel, *band(law, a, t0, t1, rel)]


def run():
    jobs = []
    for law in TERMS:
        for a in ANIONS:
            for lo, hi, step in [
                (450, 600, 10),
                (600, 750, 15),
                (750, 1150, 20),
                (1150, 1500, 25),
            ]:
                for t in range(lo, hi, step):
                    rel = 0.15 if t < 600 else 0.35 if t < 750 else 0.45
                    jobs.append((law, a, t, min(t + step, hi), rel))
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        rows = []
        for i, row in enumerate(pool.imap(one, jobs, chunksize=1)):
            rows.append(row)
            if i % 20 == 0:
                print(i, row, flush=True)
    save(
        "full_certificate",
        "law anion Tlo Thi fraction success margin depth boxes calls failed_cone",
        rows,
    )


if __name__ == "__main__":
    run()
