"""Born curvature and induction competition in an overlapping halide shell.

Each kernel uses a neutral formula-unit basis. All specific energies are in J/mol.
No iterative liquid parameter estimation. Equilibrium allocation is determined
by the compositional constraints and the chosen statistical law.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
import numpy as np
from ladder35 import CODE, R, PARAMS, BOHR, EH, RADIUS, system, pure, save, ANIONS
from liquid36 import allocation

M = 1.74756
N_CATION = np.array([5.0, 7.0, 9.0, 12.0])
N_ANION = {"F": 7.0, "Cl": 9.0}
A_CATION = np.array([0.3, 1.1, 5.5, 16.3])
PAIRS = ["".join(q) for q in combinations(CODE, 2)]


@dataclass(frozen=True)
class Inputs:
    """Sensitivity factors. Radii shifts are in Angstrom and apply before summing."""

    radii: tuple = (0.0,) * 6
    field: float = 1.0
    madelung: float = M
    shift: float = 0.0


@dataclass(frozen=True)
class Cage:
    degree: int = 12
    strain: str = "local"
    field: str = "bare"
    coexist: str = "outside"
    modes: int = 0
    z: int = 6
    params: Inputs = Inputs()

    def __post_init__(self):
        if self.degree < 0 or self.z < 2 or self.modes < 0:
            raise ValueError("invalid counts")
        if self.coexist not in ("outside", "together"):
            raise ValueError(self.coexist)

    @property
    def key(self):
        return f"{self.strain}_{self.field}_{self.coexist[:3]}_d{self.degree}_m{self.modes}_z{self.z}"

    def __call__(self, s, a, x, t):
        return run(s, a, x, t, self, False)[0]


@lru_cache(1024)
def inputs(s, a, z=6, params=Inputs()):
    idx = system(s)
    radius, alpha = PARAMS[a]
    corrections = np.array(params.radii)
    d = (
        RADIUS[idx] + radius + corrections[idx] + corrections[4 + ANIONS.index(a)]
    ) / BOHR
    alpha *= params.field
    n = 0.5 * (N_CATION[idx] + N_ANION[a]) + params.shift
    # Mean transverse and longitudinal dipole back reaction = 2 alpha_i/r^6.
    feedback = 2 * z * alpha * A_CATION[idx] / d**6
    if min(n) <= 1 or min(d) <= 0 or max(feedback) >= 1:
        raise ValueError("unphysical inputs")
    k = EH * (n - 1) * params.madelung / (z * d**3)
    delta = (d[:, None] - d[None, :]) ** 2
    pair = delta / (1 / k[:, None] + 1 / k[None, :])
    p = 0.5 * EH * alpha * (1 / d[:, None] ** 2 - 1 / d[None, :] ** 2) ** 2
    return d, k, p, pair, feedback


@lru_cache(4096)
def base(s, a, law):
    d, k, p, pair, fb = inputs(s, a, law.z, law.params)
    b = law.z * p
    if law.field == "mutual":
        b = b / (1 - 0.5 * (fb[:, None] + fb[None, :]))
    elif law.field == "none":
        b = np.zeros_like(b)
    elif law.field != "bare":
        raise ValueError(law.field)
    bracket = (k[:, None] + k[None, :]) * 0.5
    if law.strain == "none":
        pair = np.zeros_like(pair)
    coeff = {
        "none": 0.0,
        "local": 0.0,
        "global": 1.0,
        "shared": 1 / law.z,
        "axis": 1 / 3,
        "half": 0.5,
    }
    eta = coeff[law.strain]
    return k, pair * (1 - eta), eta * bracket * pair, b


def expand(s, a, law):
    if isinstance(law, Cage):
        return base(s, a, law)
    return law.kernels(s, a)


def energies(s, a, x, law):
    k, c0, c1, field = expand(s, a, law)
    q = k @ x
    A = c0 + c1 / q
    if law.coexist == "together":
        return k, A - field, -c1 / q**2, 2 * c1 / q**3, False
    return k, -field, (A, -c1 / q**2), 2 * c1 / q**3, True


def tangent(x):
    """Columns tangent to the simplex and orthonormal in the ideal metric."""
    root = np.sqrt(x)
    return root[:, None] * np.linalg.qr(root[:, None], mode="complete")[0][:, 1:]


def run(s, a, x, t, law=Cage(), response=True, extra=None):
    """(mu including ideal, Gex, Hmix, Cpex, M, strain, Sconf/R, relative curvature)."""
    x = np.asarray(x, float)
    if (
        len(x) != len(s)
        or len(set(s)) != len(s)
        or x.min() <= 0
        or abs(x.sum() - 1) > 1e-10
        or t <= 0
    ):
        raise ValueError("Invalid active simplex")
    k, W, fst, ddq, outside = energies(s, a, x, law)
    rt = R * t
    d = law.degree
    q = k @ x
    logx = np.log(x)
    xx = np.outer(x, x)
    if outside:
        A, dq = fst
    else:
        A = np.zeros_like(W)
        dq = fst
    if d:
        b, m = allocation(x, -W / (d * rt))
        mv = d * rt * (np.log(b) - logx)
    else:
        m = xx
        wx = W @ x
        mv = wx - 0.5 * x @ wx
    ax = A @ x
    ma = xx if outside else m
    sq = 0.5 * np.sum(ma * dq)
    # Integral (modes/2) RT [ln(q) - x ln(k)].
    factor = law.modes / 2
    penalty = factor * rt * (np.log(q / k) + k / q - 1)
    mx = mv + ax - 0.5 * x @ ax + sq * (k - q) + penalty
    if extra is not None:
        gx = extra[0] @ x
        mx += gx - 0.5 * x @ gx
    mu = mx + rt * logx
    if not response:
        return (mu,)
    ge = mx @ x
    h = 0.5 * (np.sum(m * W) + x @ ax)
    cp = 0.0
    sc = -x @ logx
    if d:
        B = np.diag(x) + m
        adj = np.linalg.solve(B, (m * W).sum(axis=1))
        z = W - adj[:, None] - adj[None, :]
        cp = 0.5 * np.sum(m * z * z) / (d * rt * t)
        sc -= 0.5 * d * np.sum(m * np.log(m / xx))
    if extra is not None:
        h += 0.5 * x @ extra[1] @ x
        cp += 0.5 * x @ extra[2] @ x
    if len(s) == 1:
        return mu, ge, h, cp, m, 0.0, sc, np.nan
    # Hessian: second derivatives in q for all active terms.
    kk = np.outer(k, k)
    G = (
        rt * (1 - d) * np.diag(1 / x)
        + A
        + (0.5 * np.sum(ma * ddq) - factor * rt / q**2) * kk
    )
    if not d:
        G += W
    if outside or not d:
        y = np.outer(dq @ x, k)
        G += y + y.T
    if d:
        B1 = np.eye(len(x))
        if not outside:
            B1 += np.outer((m * dq).sum(1), k) / (d * rt)
            G -= 0.5 * np.sum(m * dq * dq) / (d * rt) * kk
        G += d * rt * B1.T @ np.linalg.solve(B, B1)
    if extra is not None:
        G += extra[0]
    D = tangent(x)
    curv = np.linalg.eigvalsh(D.T @ G @ D)[0] / rt
    _, c0, c1, _ = expand(s, a, law)
    work = 0.5 * np.sum(ma * (c0 + c1 / q))
    return mu, ge, h, cp, m, work, sc, curv


def scales():
    rows = []
    for s in PAIRS:
        for a in ANIONS:
            d, k, p, u, f = inputs(s, a)
            t, h, _ = pure(s, a)
            b = 6 * p[0, 1]
            w = u[0, 1]
            rows.append(
                [
                    s,
                    a,
                    *d,
                    *k,
                    *f,
                    w,
                    b,
                    w - b,
                    w / b,
                    p[0, 1] / (R * t.mean()),
                    b / h.mean(),
                    w / h.mean(),
                ]
            )
    save(
        "competition",
        "system anion d1 d2 k1 k2 feedback1 feedback2 cost induction net ratio P_RT B_H A_H",
        rows,
    )


if __name__ == "__main__":
    scales()
