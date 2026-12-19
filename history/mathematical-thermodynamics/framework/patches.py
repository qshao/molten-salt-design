"""Exact enumeration of n coupled two-state distortions after eliminating fast coordinates."""

from math import log, lgamma
import numpy as np

from sharing import R, LI_K, output, scenarios, thermal, CENTRAL


def electronic(A, force, constraints):
    """Minimize z.A.z/2 - f.z subject to B.T z=0. Columns of B give conservation constraints."""
    A = np.asarray(A, dtype=float)
    f = np.asarray(force, dtype=float)
    B = np.asarray(constraints, dtype=float)
    if not np.allclose(A, A.T):
        raise ValueError("Response matrix must be symmetric")
    np.linalg.cholesky(A)
    response = np.linalg.solve(A, B)
    z = np.linalg.solve(A, f)
    z -= response @ np.linalg.solve(B.T @ response, B.T @ z)
    return z, -0.5 * (z @ f)


def patch(n, t, params=CENTRAL):
    """G, H, Cp per responding unit of a finite independent patch. Same S^2 convention as mean field."""
    if n <= 0 or not isinstance(n, int):
        raise ValueError("Positive integer number of responding units required")
    u, h, j = params
    k = np.arange(n + 1)
    M = 2 * k - n
    w = np.array([lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1) - n * log(2) for i in k])
    energy = -h * M - j * M * M / (2 * n)
    l = w - energy / t
    top = np.max(l, axis=-1, keepdims=True)
    v = np.exp(l - top)
    z = v.sum(axis=-1, keepdims=True)
    p = v / z
    avg = np.sum(p * energy, axis=-1, keepdims=True)
    variance = np.sum(p * (energy - avg) ** 2, axis=-1, keepdims=True)
    # Background and quantum modes evaluated independently of the ordering variables.
    g0, h0, c0 = type(LI_K)(0.0, modes=LI_K.modes).values(t)
    return tuple(
        np.squeeze(q, axis=-1) if np.ndim(q) > 0 else q
        for q in (
            u + g0 - R * t * (top + np.log(z)) / n,
            u + h0 + R * avg / n,
            c0 + R * variance / (n * t * t),
        )
    )


def run():
    ids, params = scenarios()
    t1, t2 = 884.0, 1083.0

    # Equimolar Li-K reference. Keep every inherited parameter fixed.
    def values(n, t):
        return (
            patch(n, t, params) if n else [q[:, 0] for q in thermal(t, 1.0, "contact", params)[:3]]
        )

    rows = []
    for n in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 0):
        cool = (values(n, t2)[1] - values(n, t1)[1]) / (t2 - t1)
        ent = values(n, 1176.0)[1]
        hot = (values(n, 1360.0)[1] - ent) / 184.0
        ref = values(n, 764.9768217410509)[0]
        row = [
            n or "infinite",
            ref[220],
            ent[220],
            hot[220],
            cool[220],
            cool.min(),
            cool.max(),
            sum(abs(cool - 7.6575) <= 1.0775),
        ]
        print(row[0], *(round(float(x), 3) for x in row[1:]))
        rows.append(row)
    output("patches", "size G_anchor H1176 hot_Cp cool_Cp min_cool max_cool in_pooled", rows)


if __name__ == "__main__":
    run()
