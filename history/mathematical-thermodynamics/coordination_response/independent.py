"""FLiNaK comparisons by source and scan. No estimated correction applied to the model."""

from functools import lru_cache

import numpy as np
from scores import LI_DP, metrics
from phase import NOMINAL, MASS
from population import CASES, PURE_CP
from probe import HERE
from model import state
from intervals import save
from environment import VARIANTS

TABLE = np.genfromtxt(HERE / "inputs/rudenko.csv", delimiter=",", skip_header=1)
ANL = np.genfromtxt(HERE / "inputs/anl2020.csv", delimiter=",", skip_header=1)


@lru_cache(maxsize=4096)
def heat(t, model):
    return (NOMINAL @ PURE_CP + state(NOMINAL, t, model).cp) / (NOMINAL @ MASS)


def series():
    for rate, arr in zip((20, 10, 5), TABLE.T.reshape(3, 2, -1)):
        yield f"Rudenko_{rate}", *arr
    for label, a in zip(("ANL20_S2", "ANL20_S3"), ANL.T[1:]):
        yield label, ANL[:, 0] + 273.15, a
    yield "ANL21", np.arange(500, 701, 50) + 273.15, np.array([1.63, 1.64, 1.65, 1.64, 1.66])


def run():
    rows = []
    summary = []
    for model in (*CASES, *VARIANTS):
        for name, t, y in series():
            p = np.array([heat(u, model) for u in t])
            # A temperature stress uses the two shifted temperatures separately.
            hi = np.array([heat(u + 5, model) for u in t])
            lo = np.array([heat(u - 5, model) for u in t])
            r = p - y
            for u, z, b, e in zip(t, y, p, r):
                rows.append([model.name, name, u, z, b, e, e / z])
            for b in (0.05, 0.1) if name.startswith("Rudenko") else (np.nan,):
                f = metrics(r, y * b)
                # Descriptive bias-resistant contrasts remove the scan mean.
                summary.append(
                    [
                        model.name,
                        name,
                        b,
                        *f,
                        np.mean((r - r.mean()) ** 2) ** 0.5,
                        abs(r - r.mean()).max(),
                        np.max(abs(np.r_[hi - p, lo - p])),
                        np.sum(abs(hi - y) <= y * b) if np.isfinite(b) else "",
                        np.sum(abs(lo - y) <= y * b) if np.isfinite(b) else "",
                    ]
                )
    save("external_cp", "model source T comparison prediction residual relative", rows)
    save(
        "external_scores",
        "model source relative_scale n rms worst bias scales inside scaled_rms scaled_worst demean_rms demean_worst max_effect_5K inside_plus5 inside_minus5",
        summary,
    )
    nominal = NOMINAL @ PURE_CP / (NOMINAL @ MASS)
    rows = []
    for name, t, y in series():
        rows.append(
            [
                name,
                len(t),
                t.min(),
                t.max(),
                np.mean(y),
                min(y),
                max(y),
                np.mean(y) - nominal,
                (np.mean(y) - nominal) * (NOMINAL @ MASS),
            ]
        )
    for row in LI_DP[[0, -1]]:
        t, lo, hi, p, q, r, v = row
        rows.append(
            [
                "Li_DP",
                3,
                lo,
                hi,
                v,
                min(p, q, r),
                max(p, q, r),
                v - nominal,
                (v - nominal) * (NOMINAL @ MASS),
            ]
        )
    save(
        "baseline_comparison",
        "source n Tlo Thi mean smallest largest difference_J_g_K implied_excess_J_mol_K",
        rows,
    )


if __name__ == "__main__":
    run()
