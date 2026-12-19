"""Evaluate the candidate homogeneous LiF-NaF-KF liquid at fixed pressure."""

import argparse
import json
import numpy as np
from base27 import R, CENTRAL, FLINAK
from cages import GATES, result, corrected
from phase import MASS
from population import PURE_CP
from motif_check import line
from thermal_motif import term

LAWS = ("trace", "dipole", "pair", "add", "fixed")
MOTIFS = ("flat", "triangle", "ring", "off")


def predict(x, t, law="trace", motif="flat"):
    """Mole fractions are in (LiF, NaF, KF) order. Standard is pure liquid."""
    x = np.array(x, dtype=float)
    if (
        x.shape != (3,)
        or not np.isfinite(x).all()
        or min(x) < 0
        or abs(sum(x) - 1) > 1.0e-11
    ):
        raise ValueError("Use three finite nonnegative mole fractions summing to one")
    if not FLINAK.interval[0] <= t <= FLINAK.interval[1]:
        raise ValueError("Use a temperature from 732.9 to 1360 K")
    if law not in LAWS or motif not in MOTIFS:
        raise ValueError("Unknown choice of law or ternary term")
    m = GATES[law]
    _, mu = result(x, t, m)
    h, c, _ = corrected(x, t, m)
    _, dm, dh, dc = term(x, t, motif)
    mu = mu + dm
    g = float(x @ mu)
    h = float(h + dh)
    c = float(c + dc)
    total = float(c + x @ PURE_CP)
    gamma = np.exp(mu / (R * t))
    a = x * gamma
    melting = float(line(x, motif, CENTRAL, m))
    return dict(
        gate=law,
        motif=motif,
        order=FLINAK.labels,
        x=x.tolist(),
        T_K=t,
        g_ex_J_mol=g,
        h_mix_J_mol=h,
        s_ex_J_mol_K=(h - g) / t,
        cp_ex_J_mol_K=c,
        cp_liq_J_mol_K=total,
        cp_liq_J_g_K=total / (x @ MASS),
        mu_ex_J_mol=mu.tolist(),
        gamma_liquid=gamma.tolist(),
        activity_liquid=a.tolist(),
        liquidus_K=melting,
        below_liquidus=bool(t < melting),
        below_reference_liquidus_root=bool(melting < 732.9),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("T", type=float, help="temperature in K")
    parser.add_argument(
        "x", nargs=3, type=float, help="mole fractions in LiF NaF KF order"
    )
    parser.add_argument("--law", choices=LAWS, default="trace")
    parser.add_argument("--motif", choices=MOTIFS, default="flat")
    args = parser.parse_args()
    try:
        r = predict(args.x, args.T, args.law, args.motif)
    except ValueError as e:
        parser.error(str(e))
    print(json.dumps(r, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
