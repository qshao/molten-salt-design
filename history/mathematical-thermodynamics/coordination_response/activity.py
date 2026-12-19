"""Activity checks, including a stability bound independent of the liquid mixing law."""

from scipy.optimize import brentq
import numpy as np

from phase import NOMINAL, pure_fusion
from probe import FLINAK, R
from model import state
from population import CASES
from environment import VARIANTS
from intervals import save

LOW = np.array([0.135, 0.49, 0.090])
HIGH = np.array([0.174, 0.83, 0.139])
TE = 732.9
MASS = NOMINAL @ np.array([25.938, 41.988, 58.0967])


def nist_na(t):
    # NIST Chemistry WebBook Shomate liquid minus solid, G at a common T.
    # Liquid values here are an extrapolation below 1269 K.
    a, b, c, d, e, f, g = np.array(
        [66.4335, -2.270481, 0.701306, -0.074194, 9.035070, -563.4560, 145.037]
    ) - np.array([53.00220, -5.95215, 12.56350, 0.378227, -0.489113, -592.674, 113.814])
    u = t / 1000
    return 1000 * (a * u + b * u * u / 2 + c * u**3 / 3 + d * u**4 / 4 - e / u + f) - t * (
        a * np.log(u) + b * u + c * u * u / 2 + d * u**3 / 3 - e / (2 * u * u) + g
    )


def partial(t, m):
    log_a = np.log(NOMINAL) + state(NOMINAL, t, m).mu / (R * t)
    return log_a, log_a + np.array(pure_fusion(t)) / (R * t)


def anchor():
    u = np.exp(-18895 / (R * TE))
    v = (1 - u) * np.exp(-24770 / (R * TE))
    k = NOMINAL[2] / (1 - v)
    n = (NOMINAL[1] - k * v) / (1 - u)
    return NOMINAL @ np.log([1, 1 - u, 1 - v]), 18895 * u * n + 24770 * v * k


def run():
    rows = []
    summary = []
    closure = []
    temperatures = np.linspace(959.0, 1007.0, 49)
    for m in (*CASES, *VARIANTS):
        data = np.exp([partial(t, m) for t in temperatures])
        for i, name in enumerate(["liquid", "solid"]):
            z = data[:, i]
            lo = z.min(axis=0)
            hi = z.max(axis=0)
            gap = np.maximum(0, np.maximum(np.log(lo / HIGH), np.log(LOW / hi)))
            for j, label in enumerate(FLINAK.labels):
                rows.append([m.name, name, label, lo[j], hi[j], LOW[j], HIGH[j], np.exp(gap[j])])
            summary.append([m.name, name, np.mean(gap**2) ** 0.5, max(gap), *np.exp(gap)])
    save(
        "activity",
        "model standard component low high published_low published_high min_factor",
        rows,
    )
    save(
        "activity_gap", "model standard rms_log worst_log LiF_factor NaF_factor KF_factor", summary
    )
    l0, h0 = anchor()
    for t in temperatures:
        d = 1 / TE - 1 / t
        c = np.log(t / TE) - TE * d
        for name, a in zip(
            ["liquid", "solid"], [NOMINAL @ np.array(pure_fusion(t)) / (R * t), 0.0]
        ):
            limit = NOMINAL @ np.log(HIGH) + a
            heat = (R * (l0 - limit) - (18180 + 744 + h0) * d) / c
            # Conservative lower bound on solid Cp from pure liquid minus T derivatives of fusion
            # over 732.9--1007 K. Cp_mix >= min_solid + required difference.
            closure.append([t, name, l0, h0, limit, heat, (heat + 54) / MASS])
    save(
        "closure",
        "T standard L_eutectic H_adjustment L_max mean_Cp_difference_min mean_liquid_heat_min_J_g_K",
        closure,
    )
    checks = []
    for name, delta in [("Sangster", lambda t: pure_fusion(t)[1]), ("Shomate", nist_na)]:
        need = brentq(lambda t: delta(t) / (R * t) + np.log(0.49), 900, 1269)
        for t in temperatures:
            val = delta(t)
            cap = np.exp(-val / (R * t))
            checks.append(
                [name, t, val, cap, 0.49 / cap, 0.83 / cap, val + R * t * np.log(0.49), need]
            )
    save(
        "saturation",
        "standard T G_fusion aNaF_max min_factor high_factor required_reduction_J_mol T_for_a049",
        checks,
    )


if __name__ == "__main__":
    run()
