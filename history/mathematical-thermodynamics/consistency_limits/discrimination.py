"""Three temperatures on one mixture. All enthalpies per mole of salt units."""

import numpy as np
from base27 import CENTER, LK, TEMPS, save
from shape_tests import binary
from cages import GATES
from phase import edge
from caloric_bound import necessary
from population import PURE_CP

A, B, C = TEMPS
P = (C - B) / (C - A)
FACTOR = (B - A) * P
WEIGHTS = np.array([-P, 1, P - 1])
X = np.array([0.0971, 0.5229])
RAT = (1 - X[1]) / (1 - X[0])
GUARDS = [(0, (0.0, 0.0, 0.0)), (100000, (0.00035, 3.0, 2.0))]


def targets(tag):
    x = edge(X, LK)
    h = np.stack([binary(x, float(t), GATES[tag])[0] for t in TEMPS])
    q = np.einsum("i,ijk->jk", WEIGHTS, h)
    a, b, c = h
    d = (b - a) / (B - A) - (c - b) / (C - B)
    np.testing.assert_allclose(q, FACTOR * d, atol=1.0e-10)
    # Constant composition-specific reference heat cancels identically.
    total = h + np.array(TEMPS)[:, None, None] * (x @ PURE_CP)
    np.testing.assert_allclose(q, np.einsum("i,ijk->jk", WEIGHTS, total), atol=1.0e-10)
    return (
        q[:, 0],
        (b - a)[:, 0],
        (b - a)[:, 0] - (b - a)[:, 1],
        RAT * (b - a)[:, 0] - (b - a)[:, 1],
    )


def limits(s, loss, guard):
    d = necessary(s, s, s, loss=loss, guard=guard)
    return np.array(
        [
            (d[3] - d[4]) * FACTOR,
            d[3] * (B - A),
            (d[3] - d[5]) * (B - A),
            (RAT * d[3] - d[5]) * (B - A),
        ]
    )


def main():
    order = ("three_T", "increment", "two_samples", "cancel_KF")
    spans = []
    grid = []
    template = []
    for tag in ("fixed", "add", "pair", "trace", "dipole", "joint"):
        z = targets(tag)
        for name, v in zip(order, z):
            spans.append([tag, name, v.min(), v[CENTER], v.max()])
        for loss, guard in GUARDS:
            lo = limits(0.0, loss, guard)
            hi = limits(1.0, loss, guard)
            for s in [0.9, 1.0, 1.1, 1.2, 1.25, 1.3, 1.4, 1.5]:
                for k, (name, v, a) in enumerate(zip(order, z, limits(s, loss, guard))):
                    gap = a - v.max()
                    # Gap after inflating all historical widths until touch.
                    stop = (lo[k] - v.max()) / (lo[k] - hi[k])
                    grid.append(
                        [
                            tag,
                            name,
                            loss,
                            s,
                            a,
                            gap,
                            stop,
                            gap / FACTOR if k == 0 else "",
                            2 * gap / ((C - A) * FACTOR) if k == 0 else "",
                        ]
                    )
                    if name == "three_T":
                        for drift in [0.0, 0.01, 0.02, 0.04]:
                            # If |dCp/dT| <= L, |Q_pure| <= L(B-A)(C-B)/2.
                            corr = drift * (B - A) * (C - B) / 2
                            # Treat the pure-reference errors in the two
                            # alternatives conservatively as unrelated.
                            margin = gap - 2 * corr
                            template.append(
                                [
                                    tag,
                                    loss,
                                    s,
                                    drift,
                                    corr,
                                    a - corr,
                                    v.max() + corr,
                                    margin,
                                    margin > 0,
                                    max(margin, 0) / 2,
                                    max(margin, 0) / 4,
                                ]
                            )
    save("design_scenarios", "gate contrast min central max", spans)
    save(
        "design_limits",
        "gate contrast curvature_loss scale data_floor signed_gap width_contact gap_cp gap_derivative",
        grid,
    )
    save(
        "design_drift",
        "gate curvature_loss scale drift allowance floor ceiling signed_gap separated Q_target per_H_target",
        template,
    )


if __name__ == "__main__":
    main()
