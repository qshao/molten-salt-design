"""Additional tests from independently reported calorimetric protocols."""

import numpy as np
from phase import NOMINAL, MASS, ternary_root
from population import CASES, PURE_CP
from probe import HERE
from scores import secant
from intervals import save
from environment import VARIANTS
from independent import heat

CALVET = np.genfromtxt(HERE / "inputs/calvet24.csv", delimiter=",", skip_header=1)
M = NOMINAL @ MASS


def run():
    rows = []
    scores = []
    onset = []
    bands = []
    for model in (*CASES, *VARIANTS):
        m = model.name
        temps, dt, y = CALVET.T
        p = np.array(
            [(secant(NOMINAL, t, t + d, model) + NOMINAL @ PURE_CP) / M for t, d in zip(temps, dt)]
        )
        tmid = temps + dt / 2
        centered = tmid - tmid.mean()
        for t, d, v, f in zip(temps, dt, y, p):
            rows.append([m, t, d, v, f, f - v, (f - v) / v])
        scores.append(
            [
                m,
                len(p),
                p.mean(),
                y.mean(),
                np.mean((p - y) ** 2) ** 0.5,
                max(abs(p - y)),
                max(abs((p - y) / y)),
                np.mean(p - y),
                100 * centered @ p / (centered @ centered),
                100 * centered @ y / (centered @ centered),
                np.sum(abs((p - y) / y) <= 0.01),
                np.sum(abs((p - y) / y) <= 0.02),
            ]
        )
        a, t = ternary_root(model)
        onset.append([m, *a, t, 731.05, 1.9, t - 731.05, (t - 731.05) / 1.9])
        for t in [
            750.0,
            775.0,
            800.0,
            825.0,
            850.0,
            875.0,
            900.0,
            925.0,
            950.0,
            975.0,
            1000.0,
            1050.0,
            1100.0,
            1150.0,
            1200.0,
            1250.0,
            1300.0,
            1350.0,
        ]:
            c = heat(t, model)
            bands.append([m, t, c, c / 1.0174, c / 0.9826])
    save("calvet", "model T dT observed prediction residual relative", rows)
    save(
        "calvet_scores",
        "model n pred observed rms max max_relative bias dp_per100 dy_per100 inside1pct inside2pct",
        scores,
    )
    save("onset", "model xLi xNa xK T onset band residual scaled", onset)
    save("target", "model T pred low_at_1p74pct high_at_1p74pct", bands)


if __name__ == "__main__":
    run()
