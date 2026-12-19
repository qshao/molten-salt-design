"""Contrasts between data sets, conditional on consistency of mass and phase basis."""

import numpy as np
from base28 import save, metrics, SCORE
from rb_cycle import mixture, FUS, MAXT, MINT, PER, X, PURE, HX, KAYLOR, ANCHOR, cp, jan
from lattice import reaction, old
import heavy_transfer as ht
from drop_heat import points, slope
from binary import inherited
from phase_reference import fusion

TREF = 298.15
H298_RB = 1253 * 4.184 * 25 / (372.2 - 273.15)


def contrast():
    # Exact temperature contrast using an experimental curve interpolation
    t, h, b, n = points(3, 0.50)
    take = (t >= MINT) & (t <= MAXT)
    t, h, b, n = [a[take] for a in (t, h, b, n)]
    z = mixture(t)
    pk = slope(t, b)
    details = []
    slopes = []
    for key in ["old", "trace", "coherent", "induction", "dipole"]:
        e = inherited(3, key, "base")
        h50 = e.excess(np.array(0.50))(t)[1] + t * (ht.PURE[0] + ht.PURE[3]) / 2
        h43 = e.excess(np.array(X))(t)[1] + t * PURE
        # weighted observation and prediction slopes for difference
        u = pk * b
        diff = (h50 - h43) - (h - z)
        # remove the constant by differences against the first common temperature
        d = diff - diff[0]
        slopes.append(
            [
                key,
                pk @ h,
                pk @ z,
                pk @ h50,
                pk @ h43,
                pk @ diff,
                np.linalg.norm(u),
                np.linalg.norm(u / np.sqrt(n)),
                0.1 * (pk @ z),
                *metrics(d[1:]),
            ]
        )
        for i, a in enumerate(t):
            details.append([key, a, h[i], z[i], h50[i] - h50[0], h43[i] - h43[0], d[i]])
    save(
        "rb_common",
        "key Beil50 OR43 model50 model43 residual sd_only sem_only OR10 " + SCORE,
        slopes,
    )
    save("rb_common_detail", "key T Beil50 OR43 delta50 delta43 residual", details)


def closed():
    # Anchor the 298.15 reference in two ways. Pure reference drops cancel to
    # first order in the difference. Also show maximal lever-rule cancellation
    # for a common 1:1 compound.
    t, h, b, n = points(3, 0.5)
    v = np.interp(ANCHOR, t, h)
    w = np.array([np.interp(ANCHOR, t, x) for x in np.eye(len(t))])
    a = 0.5
    lref = jan()[1](ANCHOR)
    rref = 4.184 * np.interp(ANCHOR, *KAYLOR.T) - H298_RB
    # Alternative continuation using pure liquid Cp and SP 298 intercept.
    lp = fusion(0, TREF)[1] + ht.PURE[0] * (ANCHOR - TREF)
    rp = fusion(3, TREF)[1] + ht.PURE[3] * (ANCHOR - TREF)
    li0 = jan()[0]
    c = KAYLOR[-6, 0]
    # Replace the ORNL solid continuation below 407.15 K with additive
    # crystal increments to an inner join at the last solid Kaylor point.
    add = X * li0(c) + (1 - X) * (KAYLOR[-6, 1] * 4.184 - H298_RB)
    assert np.isclose(c, 678.9)
    base = mixture(ANCHOR)
    totals = {
        "extended": base - mixture(TREF, True),
        "zero_at_zero": base - 25 * PER * 0.1849,
        "additive_to_679": base - mixture(c, True) + add,
    }
    rows = []
    for route, li, r in [("tabulated", lref, rref), ("SP", lp, rp)]:
        p = a * li + (1 - a) * r + ht.prior(3, a, ANCHOR)[1]
        q = X * li + (1 - X) * r + HX
        d = p - v
        for tag, z in totals.items():
            # If the low assemblage is a line compound and pure RbF,
            # the .43 sample has 86% of the low formation contribution.
            b43 = q - z
            rows.append(
                [
                    route,
                    tag,
                    li,
                    r,
                    v,
                    z,
                    d,
                    b43,
                    d - b43,
                    b43 - 2 * X * d,
                    np.linalg.norm(w * b),
                    np.linalg.norm(w * b / np.sqrt(n)),
                    np.sum(abs(w * b)),
                ]
            )
    save(
        "rb_absolute",
        "route low_path Li Rb Beil50 OR43 needed50 needed43 diff residual_lever Beil_sd Beil_sem Beil_box",
        rows,
    )


def historical():
    grid = np.linspace(MINT, MAXT, 382)
    ref = cp(grid)
    y = mixture(grid) - mixture(grid[0])
    series = []
    rows = []
    for key in ["old", "trace", "coherent", "induction", "dipole", "Tm", "finite_Tm"]:
        e = inherited(3, key, "base")
        _, h, c = e.excess(np.array(X))(grid)
        pred = c + PURE
        d = h - h[0] + PURE * (grid - grid[0])
        err = pred - ref
        w = err / (0.1 * ref)
        full = (
            e.excess(np.array(X))(np.array([FUS, ANCHOR]))[1]
            + np.array([FUS, ANCHOR]) * PURE
        )
        # actual predicted fusion relative to competing assemblages at FUS
        term = (
            X * fusion(0, FUS)[1] + (1 - X) * fusion(3, FUS)[1] + full[0] - FUS * PURE
        )
        base_s = 2 * X * old(3, FUS)[1]
        reaction_s = 2 * X * reaction(3, FUS, "PS")[1]
        rows.append(
            [
                key,
                *metrics(err),
                pred[0],
                pred[-1],
                pred[-1] - pred[0],
                np.sqrt(np.mean(w * w)),
                abs(w).max(),
                d[-1] - y[-1],
                np.ptp(d - y),
                full[1] - full[0],
                term,
                term - base_s,
                term - reaction_s,
            ]
        )
        for i, t in enumerate(grid):
            series.append(
                [key, t, ref[i], pred[i], err[i], w[i], d[i], y[i], d[i] - y[i]]
            )
    save(
        "rb_curve",
        "key "
        + SCORE
        + " low high change scaled_rms scaled_max delta_error range_error rise_fusion_to_anchor fusion_pure fusion_SP fusion_PS",
        rows,
    )
    save(
        "rb_curve_points",
        "key T OR_Cp pred error scaled model_rise OR_rise difference",
        series,
    )


def main():
    contrast()
    closed()
    historical()


if __name__ == "__main__":
    main()
