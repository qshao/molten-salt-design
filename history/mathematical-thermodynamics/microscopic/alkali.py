"""Hold out rubidium and cesium from the thermal response estimate."""

import numpy as np
from base import HERE, R, save, p, COLD, DS
from contact import weight, amplitude, shape, NAMES

D = np.genfromtxt(
    HERE / "inputs" / "alkali.csv", names=True, delimiter=",", dtype=None, encoding="utf-8"
)
DATA = np.genfromtxt(HERE / "inputs" / "intervals.csv", skip_header=1, delimiter=",")
RAD = D["r"]
Z = D["z"]
ALPHA = D["alpha"]
PURE = D["pure"].copy()
PURE[3] = np.polyfit(
    [1075.6, 1106.8, 1136.2, 1167.4, 1199.0],
    np.array([17274, 17855, 18383, 18896, 19349]) * 4.184,
    1,
)[0]
SALT = D["species"]
HOT_K = (1176, 1360)


def response():
    # Fluctuations from independent sources. Quadratic contrast from a
    # random site descriptor, with a geometric site count prefactor.
    # All hypotheses are normalized to KF, so there are no new amplitudes.
    for label, v in [
        ("common", np.ones(5)),
        ("radius", RAD),
        ("field", RAD**-2),
        ("volume", RAD**3),
        ("alpha", ALPHA),
        ("dipole", np.sqrt(ALPHA)),
        ("screen", ALPHA / RAD**3),
        ("induction", ALPHA / RAD**4),
    ]:
        stat = np.ones(5) if label == "common" else (v - v[0]) ** 2
        scale = stat * np.sqrt(Z) / (np.sqrt(Z[0]) + np.sqrt(Z))
        yield label, scale / scale[2]


def run():
    rows = []
    summaries = []
    ref = []
    for n in [*NAMES, "flat"]:
        fn = amplitude(n) if n != "flat" else (lambda t: [0, COLD * t, COLD])

        def sec(a, b):
            return (fn(b)[1] - fn(a)[1]) / (b - a)

        e = np.array([sec(a, b) for j, x, a, b, y, u in DATA])
        na = sec(1230, 1470)
        for rule, sc in response():
            errs = []
            for (j, x, a, b, y, u), base in zip(DATA, e):
                j = int(j)
                v = shape(weight(Z[0], Z[j], 0.5), x)[0]
                pure = x * PURE[0] + (1 - x) * PURE[j]
                pred = pure + base * v * sc[j]
                rows.append(
                    [
                        n,
                        rule,
                        SALT[j],
                        x,
                        a,
                        b,
                        y,
                        u,
                        pure,
                        y - pure,
                        sc[j],
                        pred,
                        pred - y,
                        (pred - y) / u,
                    ]
                )
                if j > 2:
                    errs.append([pred - y, (pred - y) / u])
            raw, scaled = np.array(errs).T
            summaries.append(
                [
                    n,
                    rule,
                    na * sc[1],
                    (na * sc[1] - 8.34 / 4) / (1.27 / 4),
                    *p.metrics(raw),
                    *p.metrics(scaled),
                    sum(abs(scaled) <= 1),
                    raw[0],
                    raw[3],
                ]
            )
        for j, a, b, v, s in [
            (1, 1230, 1470, 8.34 / 4, 1.27 / 4),
            (2, 884, 1083, COLD, DS),
            (3, 985, 1286, 48.2 / 4, 5.8 / 4),
            (4, 935, 1182, 96.9 / 4, 5.9 / 4),
        ]:
            c = sec(a, b)
            ref.append([n, SALT[j], a, b, v, s, c, v / c, s / c])
    save(
        "alkali_points",
        "thermal rule partner xLi low high obs scale ideal excess multiplier pred diff scaled",
        rows,
    )
    save(
        "alkali_scores",
        "thermal rule Na Na_scaled rms max rms_scaled max_scaled in6 Rb_error Cs_mid_error",
        summaries,
    )
    save(
        "alkali_targets", "thermal partner low high central scale unscaled needed needed_scale", ref
    )
    # Transfer requirements for a single equimolar cooperative mode,
    # assuming positive Cp from a fixed configurational ensemble only.
    budget = []
    for j, a, b, v, s in [
        (1, 1230, 1470, 8.34 / 4, 1.27 / 4),
        (2, 884, 1083, COLD, DS),
        (3, 985, 1286, 48.2 / 4, 5.8 / 4),
        (4, 935, 1182, 96.9 / 4, 5.9 / 4),
    ]:
        budget.append(
            [
                SALT[j],
                a,
                b,
                v,
                s,
                v / R,
                1.5 * R,
                (b - a) * v / b,
                ((b - a) * v / b) / (R * np.log(2)),
            ]
        )
    save(
        "alkali_budget",
        "partner low high excess scale excess_over_R one_MF_cap entropy_floor binary_capacity_fraction",
        budget,
    )
    print("RbF slope", PURE[3])
    for n in [*NAMES, "flat"]:
        best = min([r for r in summaries if r[0] == n], key=lambda r: r[6])
        print(*best[:2], np.round(best[2:], 2))


if __name__ == "__main__":
    run()
