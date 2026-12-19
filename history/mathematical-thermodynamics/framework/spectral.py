"""Isolate the observable contribution from the assigned IR shifts at fixed fields."""

from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

from capacity import VIB, LO, HI
from sharing import LI_K, FLINAK, output, R, observations, drives, from_partials, D, fraction
from liquid import T0

G0, H0, _ = VIB.values(T0)
S0 = (H0 - G0) / T0
TANGENT = replace(LI_K, u=LI_K.u + H0, s=S0, modes=())
NO_BANDS = replace(LI_K, modes=())


def run():
    print("At 1000 K", G0, H0, S0)
    print("High-temperature entropy", R * sum(np.log(q / p) for p, q in LI_K.modes))
    print("Zero-point offset absorbed", R * sum(p - q for p, q in LI_K.modes) / 2)
    temperatures = np.linspace(732.9, 1360, 1001)
    rows = []
    for t in temperatures:
        actual = np.array(VIB.values(t))
        delta = np.array(TANGENT.values(t)) - LI_K.values(t)
        rows.append([t, *actual, *delta])
    print("Max tangent differences", np.max(np.abs(np.array(rows)[:, -3:]), axis=0))
    output("vibration", "T G_IR H_IR Cp_IR delta_G delta_H delta_Cp", rows)
    data = observations()
    x, _, target, _ = data["liquidus"]
    table = []
    for name, pair in (("original", LI_K), ("tangent", TANGENT), ("delete", NO_BANDS)):

        def point(a):
            rho, dx, _ = fraction(a)

            def residual(t):
                f = pair.values(t)[0] - LI_K.values(t)[0]
                li, k = drives(a, t, "contact")
                return max(li + f * (rho + (1 - a) * dx), k + f * (rho - a * dx))

            if residual(732.9) < 0:
                return np.nan
            return brentq(residual, 732.9, 1360.0)

        y = np.array([point(a) for a in x])
        error = y - target
        cool = (pair.values(HI)[1] - pair.values(LO)[1]) / (HI - LO)
        comp = np.array([0.465, 0.115, 0.42])
        w = D @ comp
        rho = 2 * (D[0] + D[2]) * comp[0] * comp[2] / w
        grad = 2 * (D[0] + D[2]) * np.array([comp[2], 0, comp[0]]) / w - rho * D / w

        def nominal(t):
            dg = pair.values(t)[0] - LI_K.values(t)[0]
            return max(from_partials(comp, t, FLINAK.values(comp, t)[3] + grad * dg))

        tnom = brentq(nominal, 732.9, 1360.0) if nominal(732.9) >= 0 else ""
        table.append([name, cool, np.sqrt(np.mean(error**2)), max(abs(error)), tnom])
        print(table[-1])
    output("spectral_cases", "case cool_Cp phase_rms phase_max nominal_T", table)


if __name__ == "__main__":
    run()
