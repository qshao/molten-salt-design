"""Compute a same-sample calorimetric contrast at 1121, 1176 and 1360 K.

Input JSON fields are H_J_mol (length three) and optionally covariance
(3 by 3 in squared J/mol) and/or half_widths (length three in J/mol).
The output applies to one liquid sample at unchanged composition.
"""

import argparse
import json
from pathlib import Path
import numpy as np

from discrimination import FACTOR, WEIGHTS, TEMPS


def finite(values, shape, name):
    a = np.array(values, dtype=float)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"Invalid {name}. Supply finite values with shape {shape}")
    return a


def check(H_J_mol, covariance=None, half_widths=None):
    h = finite(H_J_mol, (3,), "enthalpies")
    # Center on the middle reading to limit cancellation from common zeros.
    q = float(WEIGHTS @ (h - h[1]))
    response = dict(T_K=TEMPS, Q_J_mol=q, early_minus_late_J_mol_K=q / FACTOR)
    if covariance is not None:
        c = finite(covariance, (3, 3), "covariance")
        tol = 1e-12 * max(float(np.max(abs(c))), 1e-20)
        if (
            np.max(abs(c - c.T)) > tol
            or np.linalg.eigvalsh(c)[0] < -tol
            or min(c.diagonal()) < 0
        ):
            raise ValueError("Covariance must be symmetric and positive semidefinite")
        var = float(WEIGHTS @ c @ WEIGHTS)
        u = max(var, 0.0) ** 0.5
        response.update(
            standard_uncertainty_Q_J_mol=u,
            standard_uncertainty_difference_J_mol_K=u / FACTOR,
        )
    if half_widths is not None:
        b = finite(half_widths, (3,), "half-widths")
        if min(b) < 0:
            raise ValueError("Half-widths must be nonnegative")
        width = float(abs(WEIGHTS) @ b)
        response.update(
            bounded_Q_J_mol=[q - width, q + width],
            bounded_difference_J_mol_K=[(q - width) / FACTOR, (q + width) / FACTOR],
        )
    return response


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    args = parser.parse_args()
    try:
        result = check(**json.loads(args.file.read_text()))
        print(json.dumps(result, allow_nan=False, indent=2))
    except (ValueError, TypeError, OSError, OverflowError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
