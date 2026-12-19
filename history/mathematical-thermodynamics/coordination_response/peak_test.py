"""Equimolar peak and finite-window calorimetry under inherited parameter uncertainty."""

import numpy as np
from probe import scenarios
from population import PURE_CP
from sharing import thermal
from robust import rows
from intervals import save


def screen(ids):
    grid = [r for r in rows("grid_balance") if r["model"] == "anchored_field"]
    assert [(r["i"], r["j"]) for r in grid] == ids
    return np.array(
        [
            float(r["worst_source_rms"]) <= 1
            and float(r["above1p5"]) <= 1
            and float(r["above2"]) == 0
            for r in grid
        ]
    )


def average(t, width, params):
    """Total equimolar Cp from an enthalpy increment over width kelvin."""
    first = thermal(t - width / 2, 1.0, "contact", params)[1]
    last = thermal(t + width / 2, 1.0, "contact", params)[1]
    return (last - first) / width + (PURE_CP[0] + PURE_CP[2]) / 2


def peaks(ids, params):
    t = np.arange(732.9, 1360.01, 1)
    cp = thermal(t, 1.0, "contact", params)[2]
    pos = cp.argmax(axis=1)
    assert np.all((pos > 0) & (pos < len(t) - 1))
    # Refine each sampled maximum in its own two-kelvin bracket.
    lo, hi = t[pos - 1, None], t[pos + 1, None]
    for _ in range(30):
        a, b = (lo * 2 + hi) / 3, (lo + hi * 2) / 3
        left = (
            thermal(a, 1.0, "contact", params)[2]
            > thermal(b, 1.0, "contact", params)[2]
        )
        lo, hi = np.where(left, lo, a), np.where(left, b, hi)
    tp = (lo + hi) / 2
    cpmax = thermal(tp, 1.0, "contact", params)[2] + (PURE_CP[0] + PURE_CP[2]) / 2
    old = average(np.array([983.5]), 199, params)
    ok = screen(ids)
    early = ok & (tp[:, 0] <= 980)
    late = ok & (tp[:, 0] >= 1060)
    save(
        "peaks",
        "i j passes early late peak_T peak_total interval884_1083",
        [
            [*p, int(q), int(e), int(lateflag), pt, val, prior]
            for p, q, e, lateflag, pt, val, prior in zip(
                ids, ok, early, late, tp[:, 0], cpmax[:, 0], old[:, 0], strict=True
            )
        ],
    )
    return ok, early, late


def run():
    ids, params = scenarios()
    ok, early, late = peaks(ids, params)
    choice = []
    table = []
    for width in [20, 40, 80, 120]:
        t = np.arange(800 + width / 2, 1300 - width / 2 + 1, 10)
        c = average(t, width, params)
        i, j = np.triu_indices(len(t), k=width // 10)
        for drift in [0.0, 0.001, 0.002]:
            for single in [False, True]:
                a, b = (np.arange(len(t)), np.arange(len(t))) if single else (i, j)
                values = c if single else c[:, j] - c[:, i]
                # Unknown common offset cancels only in a difference.
                if drift and single:
                    continue
                low = values[early]
                high = values[late]
                gap = high.min(axis=0) - low.max(axis=0)
                allowance = gap / (2 if single else 4) - drift * (t[b] - t[a]) / 2
                k = allowance.argmax()
                choice.append(
                    [
                        "single" if single else "difference",
                        width,
                        drift,
                        t[a[k]] - width / 2,
                        t[a[k]] + width / 2,
                        t[b[k]] - width / 2,
                        t[b[k]] + width / 2,
                        low[:, k].min(),
                        low[:, k].max(),
                        high[:, k].min(),
                        high[:, k].max(),
                        gap[k],
                        allowance[k],
                        early.sum(),
                        late.sum(),
                    ]
                )
        for tt, col in zip(t, c.T, strict=True):
            table.append(
                [
                    width,
                    tt,
                    col[220],
                    col.min(),
                    col.max(),
                    col[ok].min(),
                    col[ok].max(),
                    col[early].min(),
                    col[early].max(),
                    col[late].min(),
                    col[late].max(),
                ]
            )
    save(
        "heat_windows",
        "width center central low high screened_low screened_high early_low early_high late_low late_high",
        table,
    )
    save(
        "peak_design",
        "type width slope_limit T1_lo T1_hi T2_lo T2_hi early_low early_high late_low late_high gap allowed_halfwidth n_early n_late",
        choice,
    )


if __name__ == "__main__":
    run()
