"""Bound triangle and five-site loop heat costs. Revisit nominal activity."""

import numpy as np
from base27 import FLINAK, R, save, read
from certify import ivm, scalar, exp, log, pieces, box
from envelope import BOXES
from cages import GATES, result
from phase import NOMINAL, pure_fusion
from thermal_motif import term, REF
from activity import HIGH, LOW


def m(z):
    u = exp(-2 * z)
    return (1 - u) / (1 + u)


def bounds():
    rows = []
    for n in [3, 5]:
        for _, _, _, _, J0, J1, _ in BOXES:
            # w is positive and no larger than 1 for T >= REF.
            z = box(ivm(J0) / 2720, ivm(J1) / (2 * scalar(REF)))
            den = log(1 + m(ivm(J0) / (2 * scalar(REF))) ** n)
            maximum = ivm(0)
            for u in pieces(z.a, z.b, 512):
                p = m(u)
                v = 1 - p**2
                a = 1 + p**n
                q = n * p ** (n - 1) / a
                dd = (n * (n - 1) * p ** (n - 2) / a - q * q) * v * v - 2 * p * q * v
                maximum = max(maximum, (abs(dd) * u**2 / den).b)
            loss = (
                20 * scalar(R) * abs(scalar(FLINAK.motif[1])) * ivm(".00864") * maximum
            )
            for r in read("cage_boxes"):
                if int(r["J_max"]) == J1:
                    new = scalar(float(r["cp_floor"])) - loss
                    assert new > ivm(47)
                    rows.append(
                        [
                            r["gate"],
                            n,
                            J0,
                            J1,
                            float(maximum),
                            float(loss.b),
                            float(new.a),
                        ]
                    )
    save("loop_certificate", "gate n Jmin Jmax max_factor heat_loss floor", rows)


def activity():
    rows = []
    for key in ("fixed", "add", "trace", "dipole"):
        t = np.arange(959.0, 1008.0)
        mu = result(NOMINAL, t, GATES[key])[1]
        fusion = np.array([pure_fusion(u) for u in t])
        for name in ("flat", "triangle", "ring"):
            a = NOMINAL * np.exp((mu + term(NOMINAL, t, name)[1]) / (R * t[:, None]))
            for label, b in [
                ("liquid", a),
                ("solid", a * np.exp(fusion / (R * t[:, None]))),
            ]:
                lo, hi = b.min(axis=0), b.max(axis=0)
                factor = np.maximum(1.0, np.maximum(lo / HIGH, LOW / hi))
                for k, s in enumerate(FLINAK.labels):
                    rows.append(
                        [key, name, label, s, lo[k], hi[k], LOW[k], HIGH[k], factor[k]]
                    )
    save(
        "activity_windows",
        "gate motif standard species lo hi obs_min obs_max factor",
        rows,
    )


if __name__ == "__main__":
    bounds()
    activity()
