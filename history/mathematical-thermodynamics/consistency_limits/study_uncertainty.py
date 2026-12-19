"""Scenario diagnostics without interpreting an error bar as a probability law."""

import numpy as np
from itertools import product
from base27 import data, save, CENTER, PARAMS, LK
from cages import GATES, result
from cage_scores import residual, predict
from phase import edge
from motif_check import combined
from reevaluate import summarize, HEAD, screen
from tail import full

TAGS = ("fixed", "add", "pair", "trace", "dipole")


def covariance(z, rho):
    # For exchangeable correlation, separate the common and orthogonal modes.
    u = z.mean(axis=-1)
    noise = (z - u[..., None]) ** 2
    n = z.shape[-1]
    return noise.sum(axis=-1) / (1 - rho) + n * u**2 / (1 + (n - 1) * rho)


def need(residual, width, signal):
    """Allowed interval for a common gain in the published figure's units."""
    lo = (residual - width) / signal
    hi = (residual + width) / signal
    return lo.max(axis=-1), hi.min(axis=-1)


def main():
    readings = data()
    cal = []
    ratios = []
    depend = []
    screens = []
    single = []
    table = []
    cutoffs = []
    for tag in TAGS:
        m = GATES[tag]
        g, _ = residual(m)
        _, _, h, b = predict(m, "flat")
        results = combined(g, b, h)
        for t, (x, y, w) in readings.items():
            z = g[f"H{t}"]
            scale = np.max(abs(z), axis=1)
            s = np.max(abs(z - z.mean(axis=1, keepdims=True)), axis=1)
            ratios.append(
                [
                    tag,
                    t,
                    np.median(z[CENTER]),
                    z[CENTER].mean(),
                    scale[CENTER],
                    s[CENTER],
                    scale.max(),
                    s.max(),
                ]
            )
            # Interpret the plot as imposing bounds on individual deviations.
            choices = [("magnitude", abs(y))]
            if t == 1121:
                choices = [
                    ("JANAF", y + 27100 * x + 27200 * (1 - x)),
                    ("check", y + 27850 * x + 28320 * (1 - x)),
                ]
            for key, signal in choices:
                lo, hi = need(z * w, w, signal)
                gain = (z * w) / signal
                span = np.ptp(gain, axis=1)
                cal.append(
                    [
                        tag,
                        t,
                        key,
                        lo[CENTER],
                        hi[CENTER],
                        (lo - hi).min(),
                        (lo - hi).max(),
                        sum(lo <= hi),
                        span[CENTER],
                        span.min(),
                    ]
                )
            for rho in (0.0, 0.25, 0.5, 0.75, 0.9):
                score = np.sqrt(covariance(z, rho) / len(x))
                depend.append(
                    [
                        tag,
                        t,
                        rho,
                        score[CENTER],
                        np.median(score),
                        score.min(),
                        score.max(),
                    ]
                )
        # Exchangeable common error as a hypothetical tolerance metric.
        # Add the five other terms unchanged.
        for a, beta in product((0.0, 0.25, 0.5, 0.75, 0.9), repeat=2):
            q = sum(covariance(g[f"H{t}"], a if t == 1121 else beta) for t in readings)
            q += (
                (g["Cp_beil"] ** 2).sum(axis=1)
                + ((b - 749.05) / 2.1) ** 2
                + ((h - 18180.0) / 630.0) ** 2
            )
            q = np.sqrt(q / 30)
            if a == beta == 0:
                np.testing.assert_allclose(q, results[:, 0], rtol=2.0e-12)
            table.append([tag, a, beta, q[CENTER], np.median(q), q.max()])
        # Common rounding allowance across vector coordinates. End compositions
        # and all measured means are fixed separately in the main panel.
        for dx in (0.0001, 0.00035, 0.0005):
            xbar = {}
            for t, (x, y, w) in readings.items():
                if t == 1121:
                    xbar[f"H{t}"] = g[f"H{t}"]
                    continue
                hi = np.stack(
                    [
                        abs(result(edge(x + a * dx, LK), float(t), m, PARAMS)[0] - y)
                        for a in (-1, 0, 1)
                    ]
                )
                xbar[f"H{t}"] = (hi.max(axis=0) + 3) / (w - 2)
            xbar["Cp_beil"] = g["Cp_beil"]
            v = combined(xbar, b, h)
            screens.append([tag, dx, *summarize(v)])
        for lo, up in product((0.8, 1.0, 1.2, 1.5), (0.9, 1.0, 1.1, 1.25)):
            sub = {
                k: z / (lo if k == "H1121" else up if k.startswith("H") else 1.0)
                for k, z in g.items()
            }
            v = combined(sub, b, h)
            cutoffs.append([tag, lo, up, *summarize(v)])
        all_g = dict(
            **g,
            assay=((b - 749.05) / 2.1)[:, None],
            fusion=((h - 18180) / 630.0)[:, None],
        )
        for key in all_g:
            for idx in [-1, *range(all_g[key].shape[1])]:
                trial = dict(all_g)
                if idx < 0 or trial[key].shape[1] == 1:
                    del trial[key]
                else:
                    trial[key] = np.delete(trial[key], idx, axis=1)
                v = full(trial)
                single.append(
                    [
                        tag,
                        key,
                        idx + 1,
                        *v[CENTER, :3],
                        v[CENTER, 6],
                        v[:, 1].max(),
                        sum(v[:, 4] > 1),
                        sum(v[:, 5] > 0),
                        sum(screen(v)),
                    ]
                )
    save(
        "calibration_gain",
        "gate T signal lower upper min_gap max_gap feasible span min_span",
        cal,
    )
    save(
        "calibration_pattern",
        "gate T median mean raw_max centered_max grid_max grid_centered",
        ratios,
    )
    save("correlation_series", "gate T rho central median min max", depend)
    save("correlation_grid", "gate rho_cold rho_hot central median max", table)
    save("reading_stress", "gate dx " + HEAD, screens)
    save("width_stress", "gate cold hot " + HEAD, cutoffs)
    save(
        "deletion",
        "gate omit order rms max top3 group_max grid_max repeated any2 pass",
        single,
    )


if __name__ == "__main__":
    main()
