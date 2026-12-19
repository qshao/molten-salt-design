"""Pilot calculation at nominal feeds. No parameters are estimated."""

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "cycle7"))
from common import DATA, R, ps, save

A, B = DATA[15], DATA[751]
assert A.s == B.s == "NKC" and A.a == B.a == "F"
x, y = np.array(A.x), np.array(B.x)
L, U = A.t + 10, B.t - 10
ds = 1 / L - 1 / U
v = y - x


def metric(u, j):
    z = x + u * v
    a = np.min(z) if j is None else z[j]
    return np.sqrt((1 / a - 1) * np.sum(v * v / z))


def check():
    rows = []
    for j in (0, 1, 2, None):
        factor = quad(metric, 0, 1, args=(j,), epsabs=1e-13)[0]
        rows.append(
            dict(
                trial=A.s[j] if j is not None else "any",
                integral=factor,
                kJ_per_mol_per_unit_M=R * factor / ds / 1000,
            )
        )
    save(here / "geometry.csv", rows)
    trials = []
    for name, model in ps.controls().items():

        def scaled_drive(z, t):
            mu = model(A.s, A.a, z, t)
            return ps.states(A.s, A.a, mu, t)["N"][0] / t

        thermal = scaled_drive(x, L) - scaled_drive(x, U)
        composition = scaled_drive(y, U) - scaled_drive(x, U)
        assert (
            abs(thermal - composition - (scaled_drive(x, L) - scaled_drive(y, U)))
            < 1e-10
        )
        trials.append(
            dict(
                model=name,
                T_low=L,
                T_high=U,
                thermal_JmolK=thermal,
                composition_JmolK=composition,
                required_factor=thermal / composition,
                mean_dH_kJmol=thermal / ds / 1000,
                necessary_M_at_same_dH=thermal
                / ds
                / 1000
                / rows[0]["kJ_per_mol_per_unit_M"],
            )
        )
    save(here / "NaF_pilot.csv", trials)


if __name__ == "__main__":
    check()
