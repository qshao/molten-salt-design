"""Analytic enclosure of the Hessian of random-contact strain/response models.

No gridded search over chemical compositions is needed. The auxiliary scalar
is a stiffness-weighted mean distance, not a composition input.
"""

from itertools import combinations
import numpy as np
from functools import lru_cache
from ladder35 import ANIONS, R, CODE, save
from cage36 import inputs, base
from sensitivity36 import W, SOFT_LAWS


def rays(n=4):
    axes = np.eye(n)
    for mask in range(1, 2 ** (n - 1)):
        left = [k for k in range(n) if mask >> k & 1]
        right = sorted(set(range(n)) - set(left))
        # On each sign cone a feasible tangent is a nonnegative combination
        # of e_i-e_j. Either sign is equivalent and the supports are disjoint.
        yield mask, np.array([axes[i] - axes[j] for i in left for j in right])


@lru_cache(None)
def transforms():
    return list(rays())


def certify(B, tol=1.0e-7, depth=0):
    """Lower certificate via recursive subdivision on a simplex of weights."""
    value = B.min()
    if value > tol:
        return value, 1
    if depth >= 14 or min(np.diag(B)) <= tol:
        return -np.inf, 1
    i, j = np.unravel_index(B.argmin(), B.shape)
    # Bisect the edge of the negative Bernstein coefficient.
    C = B.copy()
    m = (B[i, :] + B[j, :]) * 0.5
    v = (m[i] + m[j]) * 0.5
    C[i, :] = C[:, i] = m
    C[i, i] = v
    r1, n1 = certify(C, tol, depth + 1)
    if not np.isfinite(r1):
        return r1, 1
    D = B.copy()
    D[j, :] = D[:, j] = m
    D[j, j] = v
    r2, n2 = certify(D, tol, depth + 1)
    return min(r1, r2), n1 + n2


def lower_matrices(law, a, t0, t1):
    d, k, *_ = inputs(CODE, a, law.z, law.params)
    _, u, c, b = base(CODE, a, law.core)
    # Concavity in beta=1/(RT) supplies endpoints below, tangent above.
    left = 1 / (R * t1)
    right = 1 / (R * t0)

    def value(beta):
        f, h, _ = law.response(CODE, a, 1 / (R * beta))
        return beta * (u - b + f), u - b + h

    L, _ = value(left)
    U, _ = value(right)
    middle, slope = value(0.5 * (left + right))
    hi = middle + 0.5 * (right - left) * abs(slope)
    low = np.minimum(L, U)
    assert (hi >= np.maximum(L, U) - 1.0e-10).all()
    eta = c[0, 1] / (0.5 * (k[0] + k[1]) * (u[0, 1] + c[0, 1] / (0.5 * (k[0] + k[1]))))
    return low, hi, d, k, right * eta


def interval(low, hi, d, k, g, r0, r1, relative):
    # Bound (v dot k(D-r))^2 at an interval endpoint by convexity in r.
    # 1/q = sum a_i/k_i with a_i=x_i*k_i/q. LP upper envelope via pairs.
    qinv = 1 / k.min()
    if r0 > d[0] or r1 < d[-1]:
        qinv = max_inverse(d, k, r0, r1)
    least = np.inf
    pieces = 0
    # Dual witnesses make the ideal lower bound stronger towards either end.
    trial = [(np.ones_like(k), 0.0)]
    for r, sgn in [(r0, -1.0), (r1, 1.0)]:
        f = sgn * k * (d - r)
        if f.min() >= 0:
            continue
        for part in (0.75, 0.95, 0.5):
            trial.append((np.sqrt(1 - part * f / f.min()), sgn * part))
    for mask, V in transforms():
        # Positive and negative components are fixed throughout a sign cone.
        plus = V.max(0) > 0
        mat = np.where(plus[:, None] == plus[None, :], low, hi)
        L = V @ mat @ V.T
        for r in (r0, r1):
            w = V @ (k * (d - r))
            D = L - g * qinv * np.outer(w, w)
            ok = False
            for vectors, which in trial:
                p = abs(V) @ vectors
                B = D + (1 - relative) * np.outer(p, p)
                b, n = certify(B)
                if b > 0:
                    pieces += n
                    least = min(least, b)
                    ok = True
                    break
            if not ok:
                return False, mask, r, least, pieces
    return True, 0, r1, least, pieces


def max_inverse(d, k, r0, r1):
    values = [1 / u for x, u in zip(d, k) if r0 <= x <= r1]
    for i, j in combinations(range(len(d)), 2):
        for r in (r0, r1):
            if d[i] <= r <= d[j]:
                w = (d[j] - r) / (d[j] - d[i])
                values.append(w / k[i] + (1 - w) / k[j])
    return max(values) * (1 + 1.0e-12)


def prove(law, a, relative=0.2, temps=(450.0, 1500.0), dt=25.0, levels=6):
    """Return success, witness of failure, smallest positive margin and effort."""
    tlo, thi = temps
    total = 0
    boxes = 0
    least = np.inf
    for T in np.arange(tlo, thi, dt):
        U = min(T + dt, thi)
        low, hi, d, k, g = lower_matrices(law, a, T, U)
        intervals = [(min(d), max(d), 0)]
        while intervals:
            lo, up, dep = intervals.pop()
            ok, mask, r, q, n = interval(low, hi, d, k, g, lo, up, relative)
            if not ok:
                if dep >= levels:
                    return False, T, U, lo, up, mask, 0.0, total, boxes
                mid = 0.5 * (lo + up)
                intervals.extend([(lo, mid, dep + 1), (mid, up, dep + 1)])
            else:
                boxes += 1
                total += n
                least = min(least, q)
    return True, tlo, thi, min(d), max(d), 0, least, total, boxes


def trial():
    rows = []
    for law in [W] + SOFT_LAWS:
        for a in ANIONS:
            for rel in [0.35, 0.2, 0.1, 0.0]:
                result = prove(law, a, rel)
                rows.append([law.key, a, rel, *result])
                if result[0]:
                    break
    save(
        "certificates",
        "law anion relative success Tlo Thi radius_lo radius_hi failed_cone margin pieces boxes",
        rows,
    )


def band_proof():
    rows = []
    for law in [W] + SOFT_LAWS:
        for a in ANIONS:
            for t0, t1 in [(450, 600), (600, 750), (750, 1150), (1150, 1500)]:
                for rel in (0.70, 0.60, 0.50, 0.40, 0.35, 0.20, 0.10, 0.0):
                    result = prove(law, a, rel, (t0, t1), dt=10.0)
                    if result[0]:
                        rows.append([law.key, a, t0, t1, rel, *result[-3:]])
                        break
                else:
                    raise ArithmeticError((law, a, t0, t1))
    save("certificate_bands", "law anion Tlo Thi relative margin pieces boxes", rows)


if __name__ == "__main__":
    trial()
    band_proof()
