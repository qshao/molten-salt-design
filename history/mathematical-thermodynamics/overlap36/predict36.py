"""Offline evaluation of the Study 36 finalists at a specified liquid composition.

Example
    python predict36.py --model V12 --temperature 900 LiF=.4185 NaF=.1035 KF=.378 CsF=.10
The calculation uses nominal inputs, molar formula fractions and temperatures in K.
"""

import argparse
import json
import numpy as np
from scipy.optimize import brentq
from ladder35 import R
from compatible36 import state5
from fullbound36 import C1
from volume36 import shift, Volume, base, tangent
from enclose36 import V1, V12
from neighbor36 import Neighbor, change
from rubidium36 import drives

CATIONS = dict(L="Li", N="Na", K="K", R="Rb", C="Cs")
SALTS = {v + a: (k, a) for k, v in CATIONS.items() for a in ["F", "Cl"]}
VOLUMES = dict(C1=Volume(), V1=V1, V12=V12)
OPTIONS = [j + k for j in ("", "J") for k in VOLUMES]


def parse(salts):
    if not salts or any(key not in SALTS for key in salts):
        raise ValueError("Expected Li, Na, K, Rb or Cs fluorides or chlorides.")
    halides = {SALTS[q][1] for q in salts}
    if len(halides) != 1:
        raise ValueError("All formula units must have the same anion.")
    a = halides.pop()
    if (
        any(not np.isfinite(v) or v < 0 for v in salts.values())
        or abs(sum(salts.values()) - 1.0) > 1e-10
    ):
        raise ValueError("Use finite, nonnegative mole fractions summing to one.")
    s = "".join(k for k, v in CATIONS.items() if salts.get(v + a, 0) > 0.0)
    x = np.array([salts[CATIONS[k] + a] for k in s], float)
    if min(x) < 1.0e-12:
        raise ValueError("Remove vanishing components and supply the active face.")
    return s, a, x / x.sum()


def result(salts, temperature=900.0, model="V12"):
    """Return model properties relative to pure liquids, per mole of salt."""
    if model not in OPTIONS:
        raise ValueError("Unknown model.")
    s, a, x = parse(salts)
    if not 450 <= temperature <= 1500:
        raise ValueError(
            "Choose a temperature in the stability check interval of 450 to 1500 K."
        )
    law = VOLUMES[model.removeprefix("J")]
    ds, g, H = shift(law, s, a, x)
    if model.startswith("J"):
        ds1, g1, H1 = change(Neighbor("C1", "joint", "spring", 1), s, a, x)
        ds = ds + ds1
        g += g1
        H += H1
    keys = [CATIONS[k] + a for k in s]

    def solid(t):
        mu = C1(s, a, x, t) + R * t * ds
        vals = drives(s, a, mu, t)
        return max((d, k) for k, d in vals.items()), vals

    grid = np.linspace(450.0, 1500.0, 106)
    signs = np.array([solid(u)[0][0] for u in grid])
    roots = []
    for left, right, y, z in zip(grid[:-1], grid[1:], signs[:-1], signs[1:]):
        if y * z < 0 or y == 0:
            roots.append(brentq(lambda v: solid(v)[0][0], left, right))
    if signs[-1] == 0:
        roots.append(grid[-1])
    t = float(temperature)
    mu, ge, h, cp, _ = state5(C1, s, a, x, t)
    ge += R * t * g
    mu = mu + R * t * ds
    D = tangent(x)
    rel = (
        1.0 + np.linalg.eigvalsh(D.T @ (base(s, a, x, t) + H) @ D)
        if len(x) > 1
        else np.array([])
    )
    liquidus = None
    active = []
    if roots and signs[-1] < 0 and signs[0] > 0:
        liquidus = float(max(roots))
        active = [k for k, d in solid(liquidus)[1].items() if abs(d) < 1.0e-5]
    return dict(
        model=model,
        mole_fraction=dict(zip(keys, x.tolist())),
        T_K=t,
        liquidus_K=liquidus,
        first_solids=active,
        roots_K=roots,
        largest_solid_drive_J_mol=float(solid(t)[0][0]),
        G_mix_J_mol=float(x @ mu),
        G_ex_J_mol=float(ge),
        H_mix_J_mol=float(h),
        Cp_ex_J_mol_K=float(cp),
        S_mix_J_mol_K=float((h - x @ mu) / t),
        mu_mix_J_mol=dict(zip(keys, mu.tolist())),
        activities=dict(zip(keys, np.exp(mu / (R * t)).tolist())),
        tangent_curvatures_relative_to_ideal=rel.tolist(),
        warning="Research calculation. Liquid properties below the liquidus are hypothetical. Crossing scan uses a 10 K grid. Check phase assumptions and evidence before interpretation.",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", choices=OPTIONS, default="V12")
    p.add_argument("--temperature", type=float, default=900.0)
    p.add_argument("fractions", nargs="+", metavar="salt=x")
    args = p.parse_args()
    try:
        salts = {}
        for pair in args.fractions:
            k, v = pair.split("=")
            if k in salts:
                raise ValueError("Duplicate salt supplied.")
            salts[k] = float(v)
        print(
            json.dumps(
                result(salts, args.temperature, args.model), indent=2, allow_nan=False
            )
        )
    except ValueError as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
