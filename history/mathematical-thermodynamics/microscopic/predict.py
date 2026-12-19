"""Standalone equimolar calibration and binary predictions. Standard library only.

The model is for the homogeneous liquid in the study range. Below the
liquidus a call represents a metastable liquid continuation. x = LiF.
"""

from math import exp, expm1, log, sinh, tanh
from argparse import ArgumentParser

R = 8.314462618
A = 0.08373576521193578
# static energy (J/mol), field and total coupling (K).
COEFFICIENTS = {
    "rotor": (-2069.369581504753, 669.9371062305663, 1735.436769870393),
    "mean": (-3669.8138571596032, 57.82207579917615, 1097.8721361397215),
}


def amplitude(t, name):
    u, h, j = COEFFICIENTS[name]
    lo, hi = 0.0, 1.0
    for _ in range(58):
        m = (lo + hi) / 2
        v = (h + j * m) / t
        response = 1 / tanh(v) - 1 / v if name == "rotor" else tanh(v)
        if response > m:
            lo = m
        else:
            hi = m
    if name == "rotor":
        local = log(sinh(v) / v)
        variance = 1 / v**2 - 1 / sinh(v) ** 2
    else:
        local = log((exp(v) + exp(-v)) / 2)
        variance = 1 - m * m
    g = u + R * (j * m * m / 2 - t * local)
    ent = u - R * (h * m + j * m * m / 2)
    cp = R * v * v * variance / (1 - j * variance / t)
    if name == "mean":
        for wavelength, sign in [(19, 1), (31, 1), (17.75, -1), (36.75, -1)]:
            y = 6.62607015e-34 * 299792458 * 1e6 / (1.380649e-23 * t * wavelength)
            g += sign * R * t * log(-expm1(-y))
            ent += sign * R * t * y / expm1(y)
            cp += sign * R * (0.5 * y / sinh(0.5 * y)) ** 2
    return g, ent, cp, m


def predict(x, t, name="rotor"):
    if name not in COEFFICIENTS or not 0 < x < 1 or not 732.9 <= t <= 1360:
        raise ValueError("Require 0 < xLiF < 1 and 732.9 <= T/K <= 1360 and rotor or mean")
    g, h, cp, m = amplitude(t, name)
    y = 2 * x - 1
    q = 1 - A * y
    w = (1 - y * y) / q
    wx = 2 * (A - 2 * y + A * y * y) / (q * q)
    wxx = -8 * (1 - A * A) / (q**3)
    mu1 = g * (w + (1 - x) * wx)
    mu2 = g * (w - x * wx)
    return dict(
        Gex_J_mol=w * g,
        Hex_J_mol=w * h,
        Sex_J_mol_K=w * (h - g) / t,
        Cpex_J_mol_K=w * cp,
        Cp_liquid_J_mol_K=w * cp + x * 64.183 + (1 - x) * 71.965,
        ln_activity_LiF=log(x) + mu1 / (R * t),
        ln_activity_KF=log(1 - x) + mu2 / (R * t),
        mixing_curvature_J_mol=R * t / (x * (1 - x)) + wxx * g,
        mean_projection=m,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("xLiF", type=float)
    parser.add_argument("temperature", type=float, help="K")
    parser.add_argument("--model", choices=list(COEFFICIENTS), default="rotor")
    args = parser.parse_args()
    for key, value in predict(args.xLiF, args.temperature, args.model).items():
        print(f"{key:28s} {value:14.7g}")
