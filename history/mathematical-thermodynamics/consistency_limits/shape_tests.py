"""Finite checks on enthalpy, excess heat, liquidus and ternary curvature."""

import numpy as np
from base27 import PARAMS, IDS, R, LK, LI_K, CENTRAL, save
from phase import edge, NOMINAL
from cages import GATES, geometry, response, spin_limit, corrected
from population import PURE_CP
from environment import order
from motif_check import line
from semigrand import D, whiten
from model import motif
from thermal_motif import term, weight


def turns(a, axis=-1, tol=1.0e-9):
    dx = np.diff(a, axis=axis)
    p = np.moveaxis(dx, axis, -1)
    v = np.where(abs(p) > tol, np.sign(p), 0)
    # Use the previous nonzero sign when a plateau occurs.
    if np.any(v == 0):
        idx = np.maximum.accumulate(
            np.where(v != 0, np.arange(1, v.shape[-1] + 1), 0), axis=-1
        )
        v = np.take_along_axis(
            np.pad(v, [(0, 0)] * (v.ndim - 1) + [(1, 0)]), idx, axis=-1
        )
    return np.sum(v[..., 1:] * v[..., :-1] < 0, axis=-1)


def binary(x, t, law, par=PARAMS):
    u, h, j = par
    p, _, a, _ = geometry(x)
    r, d, _, dd, _ = response(p, t, law, True)
    m, y, v, s = spin_limit(t, h * r, j)
    _, base, cp = LI_K.values(float(t))
    _, e, c = order(t, CENTRAL)
    band = base - e - LI_K.u
    H = a * (u + band - R * (h * (r - d) * m + 0.5 * j * m * m))
    C = a * (cp - c + R * v / s * (y - h * d / t) ** 2 + R * h * m * (dd - d) / t)
    return H, C


def binary_scan(name, nx=100, nt=163):
    m = GATES[name]
    x = edge(np.arange(1, nx) / nx, LK)
    t = np.linspace(732.9, 1360.0, nt)
    # Stream scenarios in blocks. Retain the full composition and temperature
    # axes for each block so turning point detection has no seam.
    line_t = line(x, "flat", PARAMS, m)
    return np.vstack(
        [
            scan_block(
                x, t, nx, m, tuple(p[k : k + 63] for p in PARAMS), line_t[k : k + 63]
            )
            for k in range(0, len(IDS), 63)
        ]
    )


def scan_block(x, t, nx, m, par, line_t):
    h, c = np.moveaxis(np.array([binary(x, u, m, par) for u in t]), 1, 0)
    h = np.pad(h, [(0, 0), (0, 0), (1, 1)])
    cpad = np.pad(c, [(0, 0), (0, 0), (1, 1)])
    bh = turns(h)
    bc = turns(cpad)
    bt = turns(c, axis=0)
    ph = turns(line_t)
    assert abs(h).max() > 2000.0
    min_ddh = np.min(np.diff(h, n=2, axis=2), axis=(0, 2)) * nx**2
    cp_peak = t[np.argmax(c[:, :, nx // 2 - 1], axis=0)]
    return np.column_stack(
        [
            np.sum(bh != 1, axis=0),
            bh.max(axis=0),
            min_ddh,
            np.sum(bc != 1, axis=0),
            bc.max(axis=0),
            np.sum(bt > 1, axis=1),
            bt.max(axis=1),
            ph,
            cp_peak,
            c.min(axis=(0, 2)),
            c.max(axis=(0, 2)),
        ]
    )


def main():
    scan = []
    snaps = []
    multi = []
    tern = []
    for name in ("add", "pair", "ind_pair", "trace", "dipole"):
        gate = GATES[name]
        for nx, nt in (
            [(100, 163), (200, 325)]
            if name in ("pair", "trace", "dipole")
            else [(100, 163)]
        ):
            vals = binary_scan(name, nx, nt)
            scan.extend([[name, nx, nt, *idx, *v] for idx, v in zip(IDS, vals)])
        x = edge(np.linspace(0.0, 1.0, 501), LK)
        for f in [733.0, 900.0, 1000.0, 1121.0, 1176.0, 1360.0]:
            H, C = binary(x, f, gate, CENTRAL)
            for r, h, c in zip(x[:, 0], H, C):
                snaps.append([name, f, r, h, c])
        k = 36
        tri = (
            np.array([[a, b, k - a - b] for a in range(1, k) for b in range(1, k - a)])
            / k
        )
        ref = D.T @ (np.eye(3) / tri[:, None, :]) @ D
        for f in np.linspace(732.9, 1360, 65):
            h, c, xx = corrected(tri, f, gate)
            _, _, dt = motif(tri, f)
            for law in ("flat", "triangle", "ring"):
                w = weight(f, law)[0]
                _, _, dh, dc = term(tri, f, law)
                cp = c + tri @ PURE_CP + dc
                rel = whiten(ref + D.T @ ((xx + (w - 1.0) * dt) / (R * f)) @ D, ref)
                multi.append(
                    [
                        name,
                        law,
                        f,
                        rel.min(),
                        cp.min(),
                        cp.max(),
                        (h + dh).min(),
                        (h + dh).max(),
                    ]
                )
        for f in np.arange(733.0, 1361.0):
            h, c, _ = corrected(NOMINAL, f, gate)
            for law in ("flat", "triangle", "ring"):
                _, _, dh, dc = term(NOMINAL, f, law)
                tern.append([name, law, f, h + dh, NOMINAL @ PURE_CP + c + dc])
    save(
        "cage_scan",
        "gate nx nt i j H_other H_turn_max Hxx_min Cp_other Cp_turn_max T_other T_turn_max liquidus_turns peak_K C_min C_max",
        scan,
    )
    save("cage_profiles", "gate T xLi H C_excess", snaps)
    save("cage_simplex", "gate motif T relative_floor min_cp max_cp min_h max_h", multi)
    save("cage_thermal", "gate motif T H Cp", tern)


if __name__ == "__main__":
    main()
