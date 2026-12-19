"""Shell-only tests and analytic distribution-free ceilings. No new simulations."""

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from base import (
    H0,
    L1,
    L2,
    D1,
    D2,
    HOT,
    HS,
    TB,
    GB,
    R,
    BASE,
    T,
    A,
    COLD,
    DS,
    p,
    CP,
    SE,
    save,
    mixing,
)
from shells import INDUCTION, Shell, PLANS, GEOM, geometry

# x is Li fraction. Equimolar anchor approximations for the two binary salts.
SPEC = {
    "K": (1176.0, H0, TB, GB, 1176.0, 1360.0, HOT, HS, 884.0, 1083.0, COLD, DS),
    "Na": (
        1360.0,
        -7381 / 4,
        p.TB[0],
        (-7381 + 2.169 * p.TB[0]) / 4,
        1230.0,
        1470.0,
        8.34 / 4,
        1.27 / 4,
        1230.0,
        1470.0,
        8.34 / 4,
        1.27 / 4,
    ),
}


def moments(s, energy, a, b):
    return (s.state(0.5, b, energy)[1] - s.state(0.5, a, energy)[1]) / (b - a)


def fit(s, h, t):
    return brentq(lambda e: s.state(0.5, t, e)[1] - h, 0.0, 50000.0)


def enthalpy(s, energy, partner):
    t, h, *_ = SPEC[partner]
    return h - s.state(0.5, t, energy)[1]


def fixed(s, partner):
    t, h, tb, gb, a, b, target, err, c, d, low, ds = SPEC[partner]
    energy = fit(s, h, t)
    raw = INDUCTION[partner]
    return [
        energy,
        raw,
        np.sqrt(energy / raw),
        s.state(0.5, tb, energy)[0] - gb,
        moments(s, energy, a, b),
        moments(s, energy, c, d),
        s.state(0.5, 818.15, energy)[5],
        s.state(0.5, 818.15, 0)[5],
        s.state(0.5, t, raw)[1],
        moments(s, raw, a, b),
        moments(s, raw, c, d),
        s.state(0.5, t, energy)[2],
    ]


def unconstrained(s, partner):
    t, h, tb, gb, a, b, target, err, c, d, low, ds = SPEC[partner]
    sec = lambda e: moments(s, e, a, b)

    def closure(e):
        # Difference left over after adding one temperature-independent energy.
        return s.state(0.5, tb, e)[0] + enthalpy(s, e, partner) - gb

    rows = []
    grid = np.linspace(0.0, 120000.0, 481)
    for name, fn in [("hot", lambda e: sec(e) - target), ("G", closure)]:
        v = np.array(list(map(fn, grid)))
        for i in np.where(v[1:] * v[:-1] < 0)[0]:
            e = brentq(fn, grid[i], grid[i + 1])
            rows.append(
                [
                    name,
                    e,
                    e / INDUCTION[partner],
                    enthalpy(s, e, partner),
                    closure(e),
                    sec(e),
                    moments(s, e, c, d),
                    s.state(0.5, tb, e)[5],
                ]
            )
        if name == "hot":
            cand = [0.0, grid[-1]]
            for i in np.where((v[1:-1] >= v[:-2]) & (v[1:-1] >= v[2:]))[0]:
                cand.append(
                    minimize_scalar(
                        lambda e: -sec(e), bounds=grid[i : i + 3 : 2], method="bounded"
                    ).x
                )
            e = max(cand, key=sec)
            rows.append(
                [
                    "peak",
                    e,
                    e / INDUCTION[partner],
                    enthalpy(s, e, partner),
                    closure(e),
                    sec(e),
                    moments(s, e, c, d),
                    s.state(0.5, tb, e)[5],
                ]
            )
    return rows


def ymax(n, c):
    k = n // 2
    return k * (1 + (k - 1) * c)


def envelope(d, c):
    return 1 + (d - 2) / 4 * (ymax(6, c) ** 2 - 1)


def limits(partner):
    t, h, tb, gb, a, b, target, err, c, d, low, ds = SPEC[partner]
    z0 = {"K": 4.1, "Na": 3.8}[partner]
    z1 = 3.0
    avg = (z0 + z1) / 2
    random = z0 * z1 / (4 * avg)
    rows = []

    def case(tag, H, lo, hi, goal):
        e = -H / random

        def limit(cos):
            return e**2 * envelope(avg, cos) / (4 * R * lo * hi)

        theta = (
            np.nan
            if limit(1) < goal
            else 90.0
            if limit(0) >= goal
            else np.degrees(np.arccos(brentq(lambda x: limit(x) - goal, 0, 1)))
        )
        rows.append([tag, lo, hi, H, goal, e, limit(0), limit(0.5), limit(1), theta])

    case("anchor", h, a, b, target)
    if partner == "K":
        case("digitized", L1, a, b, target)
        case("low_slope", L1 + D1, a, b, (L2 - D2 - L1 - D1) / (b - a))
        case("cool", h, c, d, low)
        case("cool_low", h - D1, c, d, low - ds)
    else:
        case("low", h, a, b, target - err)
    return rows


def shapes(name, s, partner, e):
    t, h, tb, gb, a, b, target, err, c, d, low, ds = SPEC[partner]
    # No residual functions. Compare the absolute shell enthalpy and its shape.
    rows = []
    if partner == "K":
        for temp in (1121, 1176, 1360):
            k, obs, unc = p.DATA.T if temp == 1121 else mixing(temp)
            pred = np.array([s.state(1.0 - v, temp, e)[1] for v in k])
            rows.append(
                [
                    name,
                    temp,
                    *p.metrics(pred - obs),
                    sum(abs(pred - obs) <= unc),
                    sum(np.isfinite(unc)),
                    len(obs),
                ]
            )
    return rows


def run():
    rows, slack, mix = [], [], []
    for name in PLANS:
        partner = "Na" if name.endswith("Na") else "K"
        s = Shell(name)
        v = fixed(s, partner)
        rows.append([name, partner, *v])
        slack.extend([name, partner, *r] for r in unconstrained(s, partner))
        mix.extend(shapes(name, s, partner, v[0]))
    save(
        "induction",
        "model partner energy bare_energy field_ratio G_error hot cool mix818 mix_random bare_H bare_hot bare_cool Cp_at_anchor",
        rows,
    )
    save(
        "compensation",
        "model partner constraint energy energy_ratio static_H G_error hot cool mix_at_Tb",
        slack,
    )
    save("induction_H", "model T rms max in n_bars n", mix)
    save(
        "ceilings",
        "partner test low high H_anchor target Emax bound90 bound60 bound0 theta_max",
        [[i, *r] for i in SPEC for r in limits(i)],
    )
    save(
        "enumeration",
        "geometry n_Li squared_vector multiplicity",
        [[tag, int(n), y, round(np.exp(l))] for tag in GEOM for n, y, l in zip(*geometry(tag))],
    )
    # Worst possible endpoint contrast using the actual regression functional
    # with positive weights on pairwise secants, not just [Tmin,Tmax].
    factor = -A @ (1 / T)
    assert abs(factor * T[0] * T[-1] - 1) < 0.05
    save(
        "cool_operator",
        "operator factor n H_input upper_excess upper_total measured scale",
        [
            ["weighted", factor, len(T), h, coef * factor, BASE + coef * factor, CP, SE]
            for h in [H0, L1 - D1]
            for coef in [(-h * 2 * (1 / 3 + 1 / 4.1)) ** 2 * envelope(3.55, 0) / (4 * R)]
        ],
    )


if __name__ == "__main__":
    run()
