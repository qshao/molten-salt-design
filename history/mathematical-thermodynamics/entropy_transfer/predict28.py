"""Small reproducible interface to the tested ten-coefficient liquid family."""

import argparse
import json
import numpy as np
from base28 import R
from final28 import FAMILIES
from quantum28 import CANDIDATES
from symbolic28 import NETS

from competition import highest
from vapor28 import pure
from assembly import SYSTEMS

FAMILIES = {
    **FAMILIES,
    **{
        k: v
        for k, v in NETS.items()
        if k in ("mix1_1", "mix2_1", "mix3_1", "switch3_1", "plus4_1")
    },
    **{k: v for k, v in CANDIDATES.items() if not k.endswith("_open")},
}


def predict(system, amounts, temperature, family="trace"):
    if system not in SYSTEMS or "R" in system:
        raise ValueError(
            "Use an active subset of LNKC in that order, at least two salts."
        )
    x = np.asarray(amounts, float)
    if (
        x.shape != (len(system),)
        or not np.all(np.isfinite(x))
        or np.min(x) <= 0
        or abs(x.sum() - 1) > 1.0e-9
    ):
        raise ValueError(
            "Use positive salt mole fractions summing to one. Omit absent components."
        )
    t = float(temperature)
    if not 550 <= t <= 1360:
        raise ValueError("The shape calculations cover 550 to 1360 K.")
    q = FAMILIES[family]
    c = q.crust(system)
    m = c.model
    s = m.build(x, second=True)
    g, h, cp = s.bulk(t)
    mu = s.partials(t)[0]
    a = x * np.exp(mu / (R * t))
    d = c.prepare(x)
    drive = d(t)
    u, j, z, v = highest(d, lo=550.0, scan=True)
    result = dict(
        system=system,
        model=family,
        coefficients=m.count,
        temperature_K=t,
        fractions=x.tolist(),
        G_excess_J_mol=float(g),
        G_mix_J_mol=float(g + R * t * (x @ np.log(x))),
        H_mix_J_mol=float(h),
        Cp_excess_J_mol_K=float(cp),
        Cp_liquid_J_mol_K=float(cp + x @ m.cp(c.ref)),
        mu_excess_J_mol=mu.tolist(),
        activity=a.tolist(),
        curvature_relative_to_ideal=float(s.curvature(t)),
        liquidus_K=float(u),
        last_solid=c.phases[j],
        solid_composition=z.tolist(),
        latent_J_per_mol_solid=float(v),
        drives_J_mol=dict(zip(c.phases, drive.tolist(), strict=True)),
        solid_favored=bool(drive.max() > 1.0e-6),
    )
    if "C" in system and t == 900.0:
        p1, p2 = pure(t)
        result["Cs_equivalent_Pa"] = float(p1 * a[-1] + 2 * p2 * a[-1] ** 2)
    return result


def main():
    p = argparse.ArgumentParser(
        description="Research model for one homogeneous liquid at fixed pressure. Positive solid drive means a formal liquid continuation."
    )
    p.add_argument("system", help="L,N,K,C for LiF,NaF,KF,CsF. Example LKC")
    p.add_argument("T", type=float)
    p.add_argument("x", type=float, nargs="+", help="mole fractions in component order")
    p.add_argument("--family", choices=tuple(FAMILIES), default="trace")
    a = p.parse_args()
    try:
        result = predict(a.system, a.x, a.T, a.family)
    except ValueError as e:
        p.error(str(e))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
