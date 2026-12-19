"""Liquidus-derived inequalities under pure terminal solids."""

from scipy.optimize import brentq
import numpy as np
from base27 import R, save
from independent_cs import X, XMASS, TS, U, CLEAN, SIDE, PURE, NAMES, inherited, HEAVY
import heavy_transfer as ht


def partial(f, x, t, s):
    g, _, _, gx, _ = f(t)
    return g + (1 - s - x) * gx


def target(x, t, s, reset=False):
    u = ht.fusion(4, t)[s]
    if reset:
        # Rematch pure Tm with a constant entropy change, pure fusion H fixed.
        u -= t / PURE[s] * ht.fusion(4, PURE[s])[s]
    ideal = -R * t * np.log(abs(x - s))
    return ideal - u, ideal


def main():
    rows = []
    act = []
    conc = []
    for i, (x, t, s, u) in enumerate(zip(X, TS, SIDE, U)):
        a, ideal = target(x, t, s)
        pure = brentq(lambda v: ht.fusion(4, v)[s], 890, 1130)
        atm = abs(x - s)
        # Ideal mixing with a pure solid would put the point here.
        ti = brentq(lambda v: target(x, v, s)[0], 480.0, 1160.0)
        for ns in (1, 2):
            tar0 = [
                target(xx, tt, s, q)
                for xx in (x, XMASS[i])
                for tt in (t - ns * u, t + ns * u)
                for q in (True, False)
            ]
            lo = min(b for b, _ in tar0)
            hi = max(b for b, _ in tar0)
            rows.append(
                [
                    x,
                    NAMES[s],
                    int(CLEAN[i]),
                    t,
                    pure,
                    ti,
                    t - ti,
                    ns,
                    a,
                    lo,
                    hi,
                    ideal,
                    1 - a / ideal,
                    max(1 - b / c for b, c in tar0),
                    np.exp(a / (R * t)),
                ]
            )
        for name in HEAVY:
            f = inherited(4, x, name)
            need = a - partial(f, x, t, s)
            act.append(
                [
                    x,
                    t,
                    NAMES[s],
                    name,
                    a,
                    a - need,
                    need,
                    np.exp(-need / (R * t)),
                    1 - np.exp(-need / (R * t)),
                ]
            )
        # How large would a purely endmember reference change have to be?
        # Force zero excess using a hypothetical constant fusion entropy.
        hh = ideal / (1 - t / pure)
        observed = ht.fusion(4, t)[s] / (1 - t / pure)
        conc.append([x, t, NAMES[s], atm, hh, observed, hh / observed])
    save(
        "cs_activity",
        "xLi solid resolved T Tpure Tideal delta_ideal widths excess min_excess max_excess ideal max_allowed_floor max_stress_floor gamma",
        rows,
    )
    save(
        "cs_solid",
        "xLi T solid law needed model gap activity_solid ideal_substitution",
        act,
    )
    save("cs_fusion", "xLi T solid fraction H_needed H_ref ratio", conc)


if __name__ == "__main__":
    main()
