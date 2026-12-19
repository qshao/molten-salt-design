"""Inequality tests for a separable ternary perturbation with unchanged binary kernel."""

import numpy as np
from base27 import save
from phase import NOMINAL
from cages import GATES
from thermal_motif import REF, COEFF
from semigrand import same_T, select, tag

COST = -COEFF * NOMINAL[0] * NOMINAL[1] * NOMINAL[2] ** 3
CUTS = (0.15, 0.175, 0.2, 0.225, 0.25)


def interval(a, b, tau):
    mask = abs(b) > 1.0e-13
    if np.any((~mask) & (abs(a) > tau)):
        return np.inf, -np.inf, -1
    # for every i, |a_i + w b_i| <= tau
    low = np.full_like(a, -np.inf)
    high = np.full_like(a, np.inf)
    low[mask] = (-tau - a[mask] * np.sign(b[mask])) / abs(b[mask])
    high[mask] = (tau - a[mask] * np.sign(b[mask])) / abs(b[mask])
    return max(0, max(low)), min(1, min(high)), np.argmin(high)


def compute(gate, filename):
    out = []
    for t in range(1000, 1301, 100):
        for sub, cut, stable in [
            ("all", 0.02, False),
            ("stable", 0.02, True),
            ("broad", 0.01, False),
            ("core", 0.05, False),
        ]:
            z, x = select(t, cut, stable)
            d, e = [
                same_T(z, x, t, (GATES[gate], k) if gate else k)
                for k in ("off", "flat")
            ]
            far = d["far"]
            if not far.any():
                continue
            a, f = [((p["diff"] - p["bet"]) / p["norm"])[far] for p in (d, e)]
            b = f - a
            for tau in CUTS:
                lo, hi, k = interval(a, b, tau)
                # By Gibbs-Helmholtz, integral of -H/T^2 equals G/T difference.
                # For G = -COST*T*w, w(REF)=1, w(t)<=hi the weighted
                # mean of -H is at least COST*(1-hi)/(1/REF-1/t).
                bound = COST * (1 - hi) / (1 / REF - 1 / t) if lo <= hi else ""
                i, j = [v[far][k] for v in d["ij"]]
                out.append(
                    [
                        t,
                        sub,
                        len(z),
                        len(a),
                        tau,
                        lo,
                        hi,
                        int(lo <= hi),
                        bound,
                        tag(z[i]),
                        tag(z[j]),
                        a[k],
                        b[k],
                    ]
                )
    save(
        filename,
        "T set states pairs target w_lo w_hi feasible exothermic_J_mol i j intercept slope",
        out,
    )


if __name__ == "__main__":
    compute(None, "motif_bounds")
    for gate in ("trace", "dipole"):
        compute(gate, gate + "_bounds")
