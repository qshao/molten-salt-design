"""Shared scalar displacement, vector polarization and locally neutral charge response."""

import numpy as np
from network_groups import LI_K, R, ensemble
from compare import save, records, OP, DIRECT


def reduce_group(scalar, polar, charge, directions, source, field, chi):
    """Rank-one, vector and neutral response in coordinates with unit stiffness.
    All coefficients are in kelvin. Energies after elimination are E0 - h.s - s.K.s/2.
    """
    n = len(directions)
    projection = np.eye(n) - np.ones((n, n)) / n
    k = scalar * np.ones((n, n)) + polar * directions @ directions.T + charge * projection
    bias = (
        np.sqrt(scalar) * source
        + np.sqrt(polar) * (directions @ field)
        + np.sqrt(charge) * (projection @ chi)
    )
    constant = -0.5 * (source**2 + field @ field + chi @ projection @ chi + np.trace(k))
    return constant, bias, k - np.diag(np.diag(k))


def directions(n):
    if n == 3:
        return np.array([[1.0, 0, 0], [-0.5, np.sqrt(0.75), 0], [-0.5, -np.sqrt(0.75), 0]])
    if n == 4:
        return np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
    raise ValueError("Use regular triangle or tetrahedron")


def cliques(s, r, t, h, j):
    """Signed total interaction with r identical cliques per site.

    Homogeneous fixed point only. The reported slope tests the contraction
    for a symmetric perturbation and bounds arbitrary incoming perturbations.
    """
    from network_groups import message

    b0 = h / t
    k = j / (r * (s - 1) * t)
    u = np.zeros_like(k) if j <= 0 else (s - 1) * k
    for _ in range(48):
        val, a, e = message(s, b0 + (r - 1) * u, k)
        diff = (val - u) / (1 - (r - 1) * a)
        u = u + diff
        if np.max(abs(diff)) < 1e-13:
            break
    else:
        raise ArithmeticError("No solution")
    b = b0 + (r - 1) * u
    _, a, e = message(s, b, k)
    _, m, p, mm, mp, pp = ensemble(s, b, k)
    dot_b = (b0 + (r - 1) * e * k) / (1 - (r - 1) * a)
    cp = R / s * (b0 * (mm * dot_b + mp * k) + r * k * (mp * dot_b + pp * k))
    ent = -R * (h * m / s + r * t * k * p / s)
    return ent, cp, abs((r - 1) * a), m / s


def run():
    from liquid import Pair

    vib = Pair(0.0, modes=LI_K.modes)
    t = np.r_[884.0, 1083.0, 1176.0, 1360.0, DIRECT, np.linspace(732.9, 1360, 251)]
    rows = []
    v = np.array([vib.values(k) for k in t])
    for tag in ("mean", "graph8"):
        ids, params = records(tag)
        _, h, j = [float(a[ids.index((10, 10)), 0]) for a in params]
        for s in (3, 4):
            for r in (1, 4):
                # Hold each squared force scale equal to the nominal positive edge strength.
                for name, factor in (
                    ("scalar", 1.0),
                    ("vector", -1 / (s - 1)),
                    ("charge", -1 / s),
                    ("equal", 1 - 1 / (s - 1) - 1 / s),
                    ("cancel", 0.0),
                    ("reverse", -1.0),
                ):
                    ent, cp, contraction, m = cliques(s, r, t, h, factor * j)
                    ent = ent + v[:, 1]
                    cool = (ent[1] - ent[0]) / 199
                    hot = (ent[3] - ent[2]) / 184
                    raw = 68.074 + OP @ ent[4:13]
                    rows.append(
                        [
                            tag,
                            s,
                            r,
                            name,
                            factor,
                            cool,
                            hot,
                            raw,
                            max(contraction),
                            min(cp),
                            max(cp),
                        ]
                    )
    save(
        "response",
        "source size groups channel net_ratio cool hot direct max_slope min_order_Cp max_order_Cp",
        rows,
    )


if __name__ == "__main__":
    run()
