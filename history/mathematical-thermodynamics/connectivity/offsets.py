"""Feasibility of a background change without choosing or fitting any offset."""

import numpy as np
from compare import save, TB, DATA, HERE
from sharing import fraction


def interval(h1, h2):
    # Reported hot interpolations and the corresponding visible bar scales
    return (
        np.maximum(-4650.49 - 136.13 - h1, -4034.39 - 198.99 - h2),
        np.minimum(-4650.49 + 136.13 - h1, -4034.39 + 198.99 - h2),
    )


def run():
    a = np.genfromtxt(
        HERE / "results/loop_grid.csv", delimiter=",", names=True, dtype=None, encoding="utf8"
    )
    gref = -18670.5 / 4 + 0.737 * TB
    rows = []
    for source, network in dict.fromkeys(zip(a["source"], a["network"])):
        r = a[(a["source"] == source) & (a["network"] == network)]
        lo, hi = interval(r["H1176"], r["H1360"])
        delta = gref - r["G_anchor"]
        q = (r["i"] == 10) & (r["j"] == 10)
        assert sum(q) == 1
        ok = (abs(r["cool"] - 7.6575) <= 1.0775) & (abs(r["direct"] - 77.08685044) <= 5.75759545)
        feasible = ok & (lo <= hi)
        good = feasible & (lo <= delta) & (delta <= hi)
        smin = (lo - delta) / TB
        smax = (hi - delta) / TB
        sabs = np.maximum(0, np.maximum(smin, -smax))
        rows.append(
            [
                source,
                network,
                len(r),
                int(sum(feasible)),
                int(sum(good)),
                lo[q][0],
                hi[q][0],
                delta[q][0],
                smin[q][0] if lo[q] <= hi[q] else "",
                smax[q][0] if lo[q] <= hi[q] else "",
                min(sabs[feasible]) if any(feasible) else "",
            ]
        )
    save(
        "offsets",
        "source network n feasible_US feasible_U central_Ulo central_Uhi central_U_G central_Slo central_Shi min_abs_S",
        rows,
    )
    # Any thermal law with the unchanged composition shape has H_i = rho_i * H_eq.
    # Compute the minimax scale via interval intersections, separately by isotherm.
    out = []
    for label, (x, t, z, b) in DATA.items():
        if label == "liquidus":
            continue
        valid = np.isfinite(b)
        rho = fraction(x[valid])[0]
        target = z[valid] / rho
        half = b[valid] / rho
        ratio = (target[:, None] - target[None, :]) / (half[:, None] + half[None, :])
        i, j = np.unravel_index(np.argmax(ratio), ratio.shape)
        out.append(
            [
                label,
                len(target),
                max(target - half),
                min(target + half),
                ratio[i, j],
                x[valid][i],
                x[valid][j],
            ]
        )
    save("shape", "set readable lower upper minimum_scale x_lower x_upper", out)


if __name__ == "__main__":
    run()
