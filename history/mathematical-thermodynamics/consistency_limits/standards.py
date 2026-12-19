"""Pure-component sensitivities for LiF-CsF. Consistent molar SI units."""

import numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy
from base27 import R, save
from independent_cs import X, TS, SIDE, U, XMASS, NAMES, PURE, HEAVY, inherited
from activities_cs import partial

# 298.15 K fusion H, S followed by Cp_liq - Cp_solid coefficients for
# 1, T, T^2, T^-2. Per mole of formula units.
DATA = {
    "Capelli2018": (
        (18277, 7.30, 64.183 - 43.309, -0.01631, -5.047e-7, 569100),
        (19959, 14.59, 70.56 - 24.291, -0.0646, 0, -590000),
    ),
    "Sprouster2022": (
        (18374.4, 42.9975 - 35.6477, 64.18256 - 42.6894, -0.017418, 0, 530113),
        (10806, 90.113 - 88.300, 74.057 - 46.810, -0.01759, 0, 8221.53),
    ),
}


def fusion(t, coeff):
    u = 298.15
    h, s, a, b, c, d = coeff
    H = (
        h
        + a * (t - u)
        + b / 2 * (t * t - u * u)
        + c / 3 * (t**3 - u**3)
        - d * (1 / t - 1 / u)
    )
    S = (
        s
        + a * np.log(t / u)
        + b * (t - u)
        + c / 2 * (t * t - u * u)
        - d / 2 * (1 / t**2 - 1 / u**2)
    )
    return H - t * S, H


def substitution(t, mu, omega=50000):
    # mu is the liquid exchange potential, solute minus solvent, on a solid basis
    # with both pure-solid chemical potentials subtracted.
    d = R * t

    def phi(q):
        return d * (xlogy(q, q) + xlogy(1 - q, 1 - q)) + omega * q * (1 - q) - mu * q

    def f(q):
        return d * np.log(q / (1 - q)) + omega * (1 - 2 * q) - mu

    br = [1.0e-13, 1 - 1.0e-13]
    if omega > 2 * d:
        v = 0.5 * (1 - np.sqrt(1 - 2 * d / omega))
        br = sorted([*br, v, 1 - v])
    candidates = [0.0, 1.0]
    for a, b in zip(br, br[1:]):
        if f(a) * f(b) <= 0:
            candidates.append(brentq(f, a, b, xtol=1.0e-15))
    v = min(candidates, key=phi)
    return v, phi(v)


def main():
    out = []
    row = []
    sd = []
    for tag, coeff in DATA.items():
        for side, q in enumerate(coeff):
            tm = brentq(lambda v: fusion(v, q)[0], 850, 1300)
            row.append(
                [tag, NAMES[side], tm, PURE[side], tm - PURE[side], fusion(tm, q)[1]]
            )
        for i, (x, t, s, u) in enumerate(zip(X, TS, SIDE, U)):

            def ff(v):
                return fusion(v, coeff[s])[0]

            def required(a, w, reset):
                d = ff(w) - (w / PURE[s] * ff(PURE[s]) if reset else 0.0)
                return -d - R * w * np.log(abs(a - s))

            a = required(x, t, False)
            alt = required(x, t, True)
            trials = [
                required(v, w, reset)
                for v in (x, XMASS[i])
                for w in (t - 2 * u, t + 2 * u)
                for reset in (False, True)
            ]
            out.append([tag, x, t, NAMES[s], a, alt, min(trials), max(trials)])
            for model in HEAVY:
                f = inherited(4, x, model)
                drive = [
                    partial(f, x, t, k)
                    + fusion(t, coeff[k])[0]
                    + R * t * np.log(abs(x - k))
                    for k in (0, 1)
                ]
                diff = drive[1 - s] - drive[s]
                for omega in [50000.0, 0.0]:
                    solute, energy = substitution(t, diff, omega)
                    sd.append(
                        [
                            tag,
                            model,
                            x,
                            t,
                            NAMES[s],
                            omega,
                            diff,
                            solute,
                            energy,
                            drive[s],
                            drive[s] - energy,
                        ]
                    )
    save("pure_alternatives", "source salt Tpure obs delta Hfus", row)
    save("liquid_alternatives", "source xLi T solid excess adjusted min max", out)
    save(
        "solid_alternatives",
        "source law xLi T solid omega exchange solute lowering pure_drive solution_drive",
        sd,
    )


if __name__ == "__main__":
    main()
