"""Digitized points, published records, and shape-free contradictions."""

import numpy as np
from base28 import IN, read, save
from independent_cs import XMASS, CSDATA

MOLES = np.array([25.938, 151.904])


def markers():
    axes = {r["series"]: r for r in read("graph", IN)}
    for r in read("markers", IN):
        series = r["series"]
        a = axes[series]
        x0, x1, y0, y1, lo, hi, dx, dy = [
            float(a[k]) for k in "x0 x1 y0 y1 low high dx_px dy_px".split()
        ]
        x, y = float(r["px"]), float(r["py"])
        c = (x - x0) / (x1 - x0)
        v = hi + (y - y0) * (lo - hi) / (y1 - y0)

        # Independent perturbations in endpoints and marker, equal pixel allowance.
        # Use corners so this also applies at the endpoints.
        def corners(z, low, h, d):
            return [
                (z + i - low - j) / (h + k - low - j)
                for i in (-d, d)
                for j in (-d, d)
                for k in (-d, d)
            ]

        cs = corners(x, x0, x1, dx)
        vs = [hi + (lo - hi) * u for u in corners(y, y0, y1, dy)]
        yield (
            series,
            r["event"],
            int(x),
            int(y),
            c,
            v,
            min(cs),
            max(cs),
            min(vs),
            max(vs),
        )


def upper(series):
    """All clearly off-invariant upper markers from the stated panel."""
    return np.array([m[4:] for m in markers() if m[:2] == (series, "upper")])


def dixon(n, kind="liquidus", mode="heat"):
    return [
        r
        for r in read("dixon", IN)
        if r["table"] == f"S{n}" and r["event"] == kind and r["mode"] == mode
    ]


def mix_span(c):
    # Deliberately stressful 100 mg batch, +/-0.1 mg on each component,
    # all weighing errors at opposite corners. No allowance for segregation.
    y = np.array([1 - c, c])
    m = y * MOLES * 100 / (y @ MOLES)
    z = (m + np.array([[0.1, -0.1], [-0.1, 0.1]])) / MOLES
    return z[:, 1] / z.sum(axis=1)


def comparison():
    m = upper("L4")
    for r, cm in zip(CSDATA, 1 - XMASS, strict=True):
        c, t, u = [float(r[k]) for k in ("xCs", "T", "u")]
        cp, tp, cl, ch, tl, th = m[np.argmin(abs(m[:, 0] - c))]
        assert abs(cp - c) < 0.005
        yield c, cm, t, u, r["star"], cp, tp, cp - c, tp - t, tl - t, th - t


def floors():
    for r in dixon(3):
        c, t, w = [float(r[k]) for k in ("Cs", "T", "width")]
        zl, zh = mix_span(c)
        a, cm, v, u, *_ = next(a for a in comparison() if a[0] == c)
        dt = abs(t - v)
        for label, low, h, k in [
            ("nominal", c, c, c),
            ("weighed", c, c, cm),
            ("batch", zl, zh, cm),
            ("envelope", zl, zh, c),
        ]:
            span = max(abs(k - low), abs(k - h))
            gap = max(0, dt - w - u)
            # Last column checks direction for terminal monotone liquidus,
            # falling on the LiF side, rising on the CsF side.
            sign = np.sign((t - v) * (c - 0.5))
            avail = h - k if sign > 0 else k - low
            yield (
                a,
                label,
                k,
                low,
                h,
                t,
                v,
                dt,
                dt / 2,
                dt / (w + u),
                gap,
                span,
                gap / span if span else "",
                avail,
                gap / avail if avail > 0 else "",
            )


def main():
    save("digits", "series event px py xCs value xl xh vl vh", markers())
    save(
        "versions",
        "xCs mass_xCs thesis u crowded journal_xCs journal dx dT dT_low dT_high",
        comparison(),
    )
    save(
        "floors",
        "xCs case thesis_xCs dixon_low dixon_high dixon_T thesis_T abs_dT nominal_K_floor nominal_width_floor gap_K dx_max slope_abs_min dx_favorable slope_monotone_min",
        floors(),
    )


if __name__ == "__main__":
    main()
