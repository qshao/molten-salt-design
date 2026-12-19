"""Isothermal hypothetical full melting enthalpy at a reported onset."""

import numpy as np
import pandas as pd
from scipy.special import xlogy
from scipy.optimize import linprog
from analyse import INPUT, M, S, ps, write
from loops import R

from events36 import HENRY, solutions
from solids36 import costs as cost


def solids(s, a, x, T, n):
    # Gibbs energy of the solid envelope relative to pure solids.
    eye = np.eye(len(x))
    cols = [eye]
    energies = [np.zeros(len(x))]
    for pair in ("LN", "NK"):
        if not set(pair) <= set(s):
            continue
        if a == "F":
            solute, h, cap = HENRY[pair]
            A = B = 0
        else:
            solute, A, B = solutions(pair, T)
            cap, h = 1, 0
        solvent = pair.replace(solute, "")
        u = np.linspace(0, cap, n + 1)[1:]
        g = (
            R * T * (xlogy(u, u) + xlogy(1 - u, 1 - u))
            + h * u
            + u * (1 - u) * (A + B * u)
        )
        energies.append(g)
        cols.append(
            np.outer(1 - u, eye[s.index(solvent)]) + np.outer(u, eye[s.index(solute)])
        )
    c = np.concatenate(energies)
    b = np.concatenate(cols)
    r = linprog(c, A_eq=b.T, b_eq=x, bounds=(0, None), method="highs")
    assert r.success and max(abs(b.T @ r.x - x)) < 1e-8
    return r.fun


def run():
    results = []
    for obs in pd.read_csv(INPUT / "fusion.csv").itertuples():
        s, a, names, x, _ = S[obs.salt]
        t = obs.onset_C + 273.15
        x = np.array(x)
        mass = x @ np.array([M[i] for i in names])

        def enthalpy(g, h=0.2):
            return g(t) - t * (g(t + h) - g(t - h)) / (2 * h)

        def pure(T):
            return x @ cost(s, a, T)[0]

        hp = enthalpy(pure)

        def hs(n, h):
            return enthalpy(lambda T: solids(s, a, x, T, n), h)

        sm = hs(4000, 0.2)
        sensitivity = (
            max(abs(sm - hs(n, h)) for n, h in [(2000, 0.2), (4000, 0.5), (8000, 0.2)])
            / mass
        )
        assert sensitivity < 0.1
        for model, m in ps.controls().items():

            def full(T):
                return pure(T) + m.state(s, a, x, T).g - solids(s, a, x, T, 4000)

            hl = m.state(s, a, x, t).enthalpy
            pred = (hp + hl - sm) / mass
            assert abs(pred - enthalpy(full) / mass) < 1e-3
            results.append(
                dict(
                    salt=obs.salt,
                    group=obs.group,
                    model=model,
                    T_K=t,
                    pure_Jg=hp / mass,
                    liquid_mix_Jg=hl / mass,
                    solid_mix_Jg=sm / mass,
                    grid_sensitivity_Jg=sensitivity,
                    pred_Jg=pred,
                    obs_Jg=obs.fusion_Jg,
                    residual_Jg=pred - obs.fusion_Jg,
                    width_Jg=obs.width_Jg,
                )
            )
    write("fusion", results)


if __name__ == "__main__":
    run()
