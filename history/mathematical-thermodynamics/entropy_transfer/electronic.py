"""Adiabatic polarization and correlated electronic zero-point energy.

Algebra on a fixed shell. No sampling of dynamical configurations.
All oscillator calculations in atomic units. Response coefficients in J/mol.
"""

from functools import lru_cache
from itertools import product, combinations
import numpy as np
from scipy.special import gammainc, gammaincc
from base28 import save, read, OUT
from lattice import BOHR
from induction import ht
from fields28 import sym, outer, isolated
from dataclasses import replace

EH = 2625499.64
CODES = "LNKC"
IDS = (0, 1, 2, 4)
A0 = np.array([0.193, 0.930, 5.05, 15.0, 15.0])
C0 = np.array([0.079, 1.54, 21.0, 129.0, 73.5])
W = 4 * C0 / (3 * A0**2)
AP = np.array([0.3, 1.1, 5.5, 16.3])
AF = np.array([7.8, 9.6, 10.7, 11.8])
D = ht.RAD[list(IDS)] / BOHR
B = np.array([1.834, 1.831, 1.745, 1.930])
CF = np.array([1.335, 2.5, 2.5, 3.4])
CP = np.array([0.0, 0.022, -0.31, 0.49])
U = np.vstack((np.eye(3), -np.eye(3)))
TAG = "shell_energies"


# Every shell is counted once per central fluoride. The finite cloud does not
# approximate an isolated chemical species. No absolute cluster energy is used.
def states(idx, kind="liquid", damp=True):
    n = len(idx)
    xyz = np.zeros((n, 7, 3))
    xyz[:, 1:] = D[idx, None] * U
    dr = xyz[:, :, None] - xyz[:, None]
    d = np.linalg.norm(dr, axis=-1)
    eye = np.eye(7, dtype=bool)
    d[:, eye] = 1.0
    unit = dr / d[..., None]
    w = np.column_stack((np.full(n, W[-1]), W[idx]))
    a = AP[idx]
    f = AF[idx].mean(axis=1)
    if kind == "fixed":
        f = np.full(n, 7.9)
    elif kind == "ion":
        f = np.full(n, A0[-1])
        a = A0[idx]
    elif kind != "liquid":
        raise KeyError(kind)
    a = np.c_[f, a]
    # The attenuation acts twice in the second-order London tail.
    h = np.sqrt(gammainc(7, 1.9 * d)) if damp else np.ones_like(d)
    h[:, eye] = 0.0
    kernel = (np.eye(3) - 3 * outer(unit, unit)) * (
        h * np.sqrt(a[:, :, None] * a[:, None, :]) / d**3
    )[..., None, None]
    k = kernel.transpose(0, 1, 3, 2, 4).reshape(n, 21, 21) + np.eye(21)
    r = np.repeat(w, 3, axis=1)
    ev = np.linalg.eigvalsh(k * outer(r, r))
    assert ev.min() > 0.0
    zp = 0.5 * (np.sqrt(ev).sum(-1) - r.sum(-1))
    # Independent check by second order expansion of the trace.
    c6 = 1.5 * outer(a * w, a * w) / (w[:, :, None] + w[:, None, :])
    london = -0.5 * np.sum(c6 * h**2 / d**6, axis=(1, 2))
    # Static forcing. Include an anion-only drive and an open-cluster stress.
    q = np.r_[-1.0, np.ones(6)]
    g = np.ones_like(d)
    g[:, eye] = 0.0
    if damp:
        tail = gammaincc(5, B[idx] * D[idx])
        g[:, 0, 1:] -= CF[idx] * tail
        g[:, 1:, 0] -= CP[idx] * tail
    e = np.sum((q * g / d**2)[..., None] * unit, axis=2) * np.sqrt(a)[..., None]
    bare = -0.5 * np.sum(e[:, 0] ** 2, axis=-1)
    v = e.reshape(n, 21)
    rhs = np.stack((v * (np.arange(21) < 3), v), axis=-1)
    pol = -0.5 * np.sum(rhs * np.linalg.solve(k, rhs), axis=1)
    assert (pol[:, 0] <= bare + 1.0e-10).all()
    return ev[:, 0] ** 0.5, EH * np.column_stack((bare, pol, london, zp, zp - london))


def build():
    names = []
    y = []
    idx = np.array(list(product(range(4), repeat=6)))
    occ = (idx[..., None] == np.arange(4)).sum(axis=1)
    p, j, n = np.unique(occ, axis=0, return_inverse=True, return_counts=True)
    info = []
    for kind in ("liquid", "fixed", "ion"):
        for damp in (False, True):
            label = kind + ("_soft" if damp else "_bare")
            s, v = states(idx, kind, damp)
            for a, b in zip(
                ("F", "coupled", "open", "pair", "zero", "beyond"), v.T, strict=True
            ):
                names.append(label + "_" + a)
                y.append(np.bincount(j, b) / n)
                info.append([label, a, s.min(), b.min(), b.max()])
    save("shell_scales", "mode term min_omega lo hi", info)
    save(
        TAG,
        [*CODES, "mult", *names],
        [
            list(i) + [k] + list(v)
            for i, k, v in zip(p, n, np.stack(y, axis=1), strict=True)
        ],
    )
    save(
        "shell_spectrum",
        "ion alpha_free C6_free omega alpha_melt alpha_F r_A b cF cM",
        [
            [k, *row]
            for k, row in zip(
                CODES + "F",
                zip(
                    A0,
                    C0,
                    W,
                    *[np.r_[a, np.nan] for a in (AP, AF, D * BOHR, B, CF, CP)],
                    strict=True,
                ),
                strict=True,
            )
        ],
    )
    coefficients.cache_clear()


@lru_cache(None)
def coefficients(sys, code):
    data = read(TAG, OUT)
    inds = [CODES.index(i) for i in sys]
    rows = [r for r in data if sum(int(r[CODES[i]]) for i in inds) == 6]
    p = np.array([[int(r[k]) for k in sys] for r in rows])
    v = np.zeros(len(rows))
    for term in code.split("+"):
        v += np.array([float(r[term]) for r in rows])
    pure = np.array([v[p[:, i] == 6][0] for i in range(len(sys))])
    v -= p @ pure / 6
    c = v * np.array([int(r["mult"]) for r in rows])
    n = len(sys)

    # Degree-six monomials and their first and second derivative coefficients.
    def poly(z):
        from itertools import combinations_with_replacement

        b = np.array(
            [
                np.bincount(s, minlength=n)
                for s in combinations_with_replacement(range(n), z)
            ]
        )
        return b, {tuple(r): i for i, r in enumerate(b)}

    b1, u1 = poly(5)
    b2, u2 = poly(4)
    a = np.zeros((len(b1), n))
    b = np.zeros((len(b2), n, n))
    for q, w in zip(p, c, strict=True):
        for i in np.flatnonzero(q):
            d = q - np.eye(n, dtype=int)[i]
            a[u1[tuple(d)], i] += w * q[i]
            for j in np.flatnonzero(d):
                b[u2[tuple(d - np.eye(n, dtype=int)[j])], i, j] += w * q[i] * d[j]
    pairs = []
    for i, j in combinations(range(n), 2):
        use = p[:, i] + p[:, j] == 6
        y = np.zeros(7)
        y[p[use, i]] = c[use]
        # Power basis of the binary excess on the normalized pair.
        q = np.polynomial.Polynomial([0.0, 1.0])
        f = sum(weight * q**r * (1 - q) ** (6 - r) for r, weight in enumerate(y))
        pairs.append((i, j, f, f.deriv(), f.deriv(2)))
    return p, c, b1, a, b2, b, pairs


def correction(sys, code, x, second):
    p, c, b1, a, b2, b, pairs = coefficients(sys, code)

    def prod(p):
        z = np.ones(x.shape[:-1] + (len(p),))
        for i in range(len(sys)):
            z *= np.power(x[..., i, None], p[:, i])
        return z

    v = prod(p) @ c
    dv = prod(b1) @ a
    dd = np.einsum("...p,pij->...ij", prod(b2), b) if second else None
    E = np.eye(len(sys))
    for i, j, f, f1, f2 in pairs:
        s = x[..., i] + x[..., j]
        if second and np.any(s <= 0.0):
            raise ValueError("absent pair")
        r = x[..., i] / np.where(s > 0, s, 1.0)
        u = E[i] + E[j]
        z = E[i] - r[..., None] * u
        v -= s * s * f(r)
        dv -= s[..., None] * (2 * f(r)[..., None] * u + f1(r)[..., None] * z)
        if second:
            dd -= (
                2 * f(r)[..., None, None] * outer(u, u)
                + f1(r)[..., None, None] * sym(u, z)
                + f2(r)[..., None, None] * outer(z, z)
            )
    return v, dv, dd


def term(m, tag, x, second):
    _, base, key = m.response.split(":")
    if base == "old":
        a, b, c = isolated(replace(m, response="large:optical:6"), tag, x, second)
    else:
        assert base == "none"
        a, b, c = (
            np.zeros(x.shape[:-1]),
            np.zeros_like(x),
            np.zeros_like(outer(x, x)) if second else None,
        )
    # Store the complete nonbinary increment in a single bookkeeping slot.
    if tag == m.edges[0]:
        g, d, h = correction(m.sys, key, x, second)
        a += g
        b += d
        if second:
            c += h
    return a, b, c


if __name__ == "__main__":
    build()
