"""Induction after subtracting each binary's already counted field variance."""

from itertools import combinations
import numpy as np
from base28 import save
from lattice import BORN, EPS, ELEC, BOHR, VOL
import heavy_transfer as ht

# molar Coulomb constant for e and angstrom, J A/mol
KE = 1.389354576e6
STRENGTH = ht.ALPHA * BOHR**3
FIELD = BORN / ht.RAD**2
CRYSTAL = ELEC - ELEC[0]
LOCAL = {
    "born": (STRENGTH, FIELD),
    "charge": (STRENGTH, 1 / ht.RAD**2),
    "screen": (STRENGTH, FIELD / np.sqrt(EPS)),
    "strong": (STRENGTH, FIELD / EPS),
    "cavity": (STRENGTH, FIELD * (EPS + 2) / (3 * EPS)),
    "optical": (CRYSTAL, FIELD),
    "opt_screen": (CRYSTAL, FIELD / np.sqrt(EPS)),
    "lattice": (STRENGTH, BORN / (VOL[:5] / 2) ** (2 / 3)),
}


def outer(a, b):
    return a[..., None] * b[..., None, :]


def sym(a, b):
    return outer(a, b) + outer(b, a)


def residual(m, tag, x, second=False):
    """U=x_i x_j C (alpha_bar-alpha_projected). Derivatives on the simplex."""
    from assembly import maps

    if m.response.startswith("tree:"):
        from symbolic28 import tree

        return tree(m, tag, x, second)
    if m.response.startswith("q:"):
        from electronic import term

        return term(m, tag, x, second)
    if ":" in m.response:
        return isolated(m, tag, x, second)
    a, b, i, j = maps(m, tag)
    al, field = LOCAL[m.response]
    al = al[list(m.ids)]
    field = field[list(m.ids)]
    d = x @ b
    mask = d <= 0.0
    if second and mask.any():
        raise ValueError("No Hessian for absent Kohler pair")
    d = np.where(mask, 1.0, d)
    r = (x @ a) / d
    r1 = (a - r[..., None] * b) / d[..., None]
    da = al[i] - al[j]
    c = -KE * (field[i] - field[j]) ** 2
    v = c * (x @ al - al[j] - da * r)
    v1 = c * (al - da * r1)
    ei, ej = np.eye(len(a))[[i, j]]
    w = x[..., i] * x[..., j]
    w1 = x[..., i, None] * ej + x[..., j, None] * ei
    g = w * v
    grad = w1 * v[..., None] + w[..., None] * v1
    if not second:
        return g, grad, None
    v2 = c * da * sym(r1, b) / d[..., None, None]
    hess = sym(ei, ej) * v[..., None, None] + sym(w1, v1) + w[..., None, None] * v2
    return g, grad, hess


def main():
    rows = []
    terms = []
    for name, (a, v) in LOCAL.items():
        for j in range(5):
            rows.append([name, j, a[j], v[j]])
        for i, j in combinations(range(5), 2):
            for k in range(5):
                if k in (i, j):
                    continue
                c = -KE * (v[i] - v[j]) ** 2
                terms.append([name, i, j, k, c, c * (a[k] - 0.5 * (a[i] + a[j]))])
    save("field_scales", "method i alpha f", rows)
    save("field_channels", "method i j k prefactor coeff_mugg", terms)


if __name__ == "__main__":
    main()


def damp(x, code):
    """Isolated center occupancy x times the chance of n-2 other sites being unlike it."""
    if code == "soft":
        # Geometric distribution of four additional contacts, mean shell six.
        v = 1 + 4 * x
        return x / v, 1 / v**2, -8 / v**3
    if code == "shell":
        from shell_entropy import PROB, SHELL

        return np.tensordot(PROB, np.array([damp(x, int(n)) for n in SHELL]), axes=1)
    q = int(code) - 2
    if q == 0:
        return x, 1 + 0 * x, 0 * x
    if q < 2:
        raise ValueError(q)
    v = 1 - x
    return x * v**q, v**q - x * q * v ** (q - 1), q * v ** (q - 2) * ((q + 1) * x - 2)


def isolated(m, tag, x, second):
    from assembly import SYSTEMS

    scheme, which, n = m.response.split(":")
    rank = 1
    if "x" in n:
        n, code = n.split("x")
        rank = int(code)
        if rank not in (1, 2, 3):
            raise ValueError(rank)
    a, f = LOCAL[which]
    i, j = SYSTEMS[tag]
    u, v = m.ids.index(i), m.ids.index(j)
    e = np.eye(len(m.ids))
    w = x[..., u] * x[..., v]
    dw = x[..., u, None] * e[v] + x[..., v, None] * e[u]
    d = 0.0 * w
    dd = 0.0 * x
    k = 0.0 * outer(x, x) if second else None
    for r, id in enumerate(m.ids):
        if id in (i, j):
            continue
        if scheme == "large" and id < j:
            continue
        if scheme == "light" and (i != 0 or id < j):
            continue
        if scheme not in ("all", "large", "light"):
            raise ValueError(scheme)
        g, h, ddg = damp(x[..., r], n)
        z = -rank * KE * a[id] * (f[i] - f[j]) ** 2
        d += z * g
        dd[..., r] = z * h
        if second:
            k[..., r, r] = z * ddg
    val = w * d
    grad = dw * d[..., None] + w[..., None] * dd
    if second:
        k = w[..., None, None] * k + d[..., None, None] * sym(e[u], e[v]) + sym(dw, dd)
    return val, grad, k


def multinomial(m, x, powers, mult, second):
    n = len(m.ids)
    p = np.zeros(n, int)
    p[: len(powers)] = powers
    eye = np.eye(n, dtype=int)

    def fn(q):
        if np.any(q < 0):
            return np.zeros(x.shape[:-1])
        return mult * np.prod(x**q, axis=-1)

    d = np.stack([p[i] * fn(p - e) for i, e in enumerate(eye)], axis=-1)
    k = None
    if second:
        k = np.stack(
            [
                np.stack(
                    [
                        p[i] * (p[j] - int(i == j)) * fn(p - e - v)
                        for j, v in enumerate(eye)
                    ],
                    axis=-1,
                )
                for i, e in enumerate(eye)
            ],
            axis=-2,
        )
    return fn(p), d, k
