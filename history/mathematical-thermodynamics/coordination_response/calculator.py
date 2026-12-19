"""Command-line calculator for an assumed homogeneous LiF–NaF–KF liquid."""

import argparse
import json
import numpy as np
from probe import R, FLINAK
from model import state
from phase import MASS, liquidus
from population import FIXED, TILT, RELAX, PURE_CP
from environment import ANCHOR, WEIGHT, STATIC_ANCHOR, ANCHOR_ADD, REPEAT_ANCHOR

MODELS = {
    m.name: m
    for m in (ANCHOR, FIXED, TILT, RELAX, WEIGHT, STATIC_ANCHOR, ANCHOR_ADD, REPEAT_ANCHOR)
}


def calculate(x, t, m):
    x = np.asarray(x, dtype=float)
    if x.shape != (3,):
        raise ValueError("Supply one vector of three mole fractions")
    v = state(x, t, m)
    line = liquidus(x, m)
    cap = x @ PURE_CP + v.cp
    return dict(
        model=m.name,
        liquid_parameters=m.count,
        temperature_K=t,
        components=FLINAK.labels,
        x=x.tolist(),
        liquidus_K=float(line),
        below_liquidus=bool(t < line - 1.0e-7),
        g_excess_J_mol=float(v.g),
        h_mix_J_mol=float(v.h),
        entropy_excess_J_mol_K=float((v.h - v.g) / t),
        Cp_excess_J_mol_K=float(v.cp),
        Cp_total_J_mol_K=float(cap),
        Cp_total_J_g_K=float(cap / (x @ MASS)),
        mu_excess_J_mol=v.mu.tolist(),
        partial_h_excess_J_mol=v.partial_h.tolist(),
        activity_pure_liquid_reference=(x * np.exp(v.mu / (R * t))).tolist(),
        note="Exploratory homogeneous liquid. Below the liquidus this is a continuation. No engineering qualification.",
    )


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    for k in ("LiF", "NaF", "KF", "temperature_K"):
        cmd.add_argument(k, type=float)
    cmd.add_argument("--model", choices=MODELS, default=ANCHOR.name)
    args = cmd.parse_args()
    try:
        result = calculate([args.LiF, args.NaF, args.KF], args.temperature_K, MODELS[args.model])
    except ValueError as exc:
        cmd.error(str(exc))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
