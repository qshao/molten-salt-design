"""Use the fitted 10-coefficient liquid model. Standard library only.

All three mole fractions must be positive. Outside a stable liquid region
the returned liquid values describe an extrapolation, not the phase assemblage.
"""

from argparse import ArgumentParser
from math import exp, log, atanh, isfinite
from predict import R, A, amplitude

MOTIF = {"mean": -0.25759695136318056, "rotor": -0.2611223151106355}
ETA = 2 * atanh(A) / log(4.1 / 3.0)
W = tuple((v / 3.0) ** ETA for v in (3.0, 3.8, 4.1))


def pure_fusion(t):
    return tuple(
        g + t * a + b * t * t - c * t * log(t) - d / t
        for g, a, b, c, d in [
            (14518.0, 128.435, 0.008709, 21.494, 265000.0),
            (10847.0, 156.584, 0.004950, 23.978, 107000.0),
            (13763.0, 127.035, 0.007211, 20.962, 0.0),
        ]
    )


def liquid(x, t, name="mean"):
    if (
        len(x) != 3
        or not all(isfinite(v) and v > 0 for v in x)
        or abs(sum(x) - 1) > 1.0e-10
        or not 732.9 <= t <= 1360.0
    ):
        raise ValueError("Use three positive fractions that sum to one and 732.9 <= T/K <= 1360")
    if name not in MOTIF:
        raise ValueError("Use mean or rotor")
    # Li-Na constant-excess-Cp reference and Na-K linear Gibbs term.
    h = -7381.0 / 4
    cp = 8.34 / 4
    tb = 922.060498
    b = h - cp * 1360.0
    g = b + (h + 2.169 * tb / 4 - b) * t / tb - t * cp * log(t / tb)
    energies = [
        (0, 1, (g, h + cp * (t - 1360), cp)),
        (0, 2, amplitude(t, name)[:3]),
        (1, 2, ((-355.0 + 2.541 * t) / 4, -355.0 / 4, 0.0)),
    ]
    d = sum(u * v for u, v in zip(W, x))
    q = 20 * x[0] * x[1] * x[2] ** 3 * MOTIF[name]
    values = [R * t * q, 0.0, 0.0]
    mu = [R * t * q * (n / v - 4) for n, v in zip((1, 1, 3), x)]
    for i, j, y in energies:
        factor = 2 * (W[i] + W[j]) * x[i] * x[j] / d
        for k in range(3):
            values[k] += factor * y[k]
            mu[k] += factor * y[0] * ((int(k == i) + int(k == j)) / x[k] - W[k] / d)
    cp0 = sum(v * c for v, c in zip(x, (64.183, 72.989, 71.965)))
    loga = [log(v) + m / (R * t) for v, m in zip(x, mu)]
    return dict(
        Gex_J_mol=values[0],
        Hex_J_mol=values[1],
        Sex_J_mol_K=(values[1] - values[0]) / t,
        Cpex_J_mol_K=values[2],
        Cp_liquid_J_mol_K=cp0 + values[2],
        ln_activity=loga,
    )


def drive(x, t, name):
    z = liquid(x, t, name)["ln_activity"]
    li, na, k = (v + u / (R * t) for u, v in zip(pure_fusion(t), z))
    return li, log(exp(na) + exp(li - 18895 / (R * t))), log(exp(k) + exp(na - 24770 / (R * t)))


def liquidus(x, name="mean"):
    lo, hi = 732.9, 1360.0
    if max(drive(x, lo, name)) < -1.0e-8 or max(drive(x, hi, name)) > 0:
        raise ValueError("No liquidus bracket in model range")
    for _ in range(51):
        t = (lo + hi) / 2
        if max(drive(x, t, name)) > 0:
            lo = t
        else:
            hi = t
    return (lo + hi) / 2


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("x", nargs=3, type=float, help="mole fractions in LiF NaF KF order")
    parser.add_argument("T", type=float, help="kelvin")
    parser.add_argument("--model", choices=list(MOTIF), default="mean")
    args = parser.parse_args()
    result = liquid(args.x, args.T, args.model)
    tl = liquidus(args.x, args.model)
    print("Predicted liquidus (K)", round(tl, 4))
    if args.T < tl:
        print("Below liquidus. Liquid values are metastable extrapolations.")
    for key, val in result.items():
        print(key, val)
