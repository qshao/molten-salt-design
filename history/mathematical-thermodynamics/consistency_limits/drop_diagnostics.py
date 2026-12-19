"""Contrast reliability and pure references independent of a mixture model."""

import numpy as np
from base27 import INPUTS, save
from drop_heat import PRINTED, points, curvature, scatter
from independent_cs import rms


def distribution(t, h, s):
    c = curvature(t, s)
    return c @ h, np.linalg.norm(c * s)


def pure():
    # JANAF KF and two new CsF assessments. Enthalpy increment from 298 K
    # solid to the liquid, using constant liquid Cp.
    source = [
        ("KF", "JANAF", 14139.0, 71.965),
        ("CsF", "Sprouster", 10806.0, 74.057),
        ("CsF", "Capelli", 19959.0, 70.56),
    ]
    rows = []
    for j, tag, A, B in source:
        if j == "KF":
            t, h, b, n = points(2, 0.0)
        else:
            t, h, b = np.loadtxt(
                INPUTS / "beilmann_cs.csv", delimiter=",", skiprows=1
            ).T
        gap = h - A - B * (t - 298.15)
        q, w = scatter(t, h, b)
        u, v = scatter(t, h, np.ones_like(b))
        c, d = distribution(t, h, b)
        rows.append(
            [
                j,
                tag,
                len(t),
                min(gap),
                np.mean(gap),
                max(gap),
                rms(gap),
                rms(gap / b),
                max(abs(gap / b)),
                sum(gap > 0),
                q,
                w,
                u,
                v,
                c,
                d,
            ]
        )
    save(
        "drop_pure",
        "salt reference n min mean max rms scaled max_scaled positive slope se equal equal_se curvature sigma",
        rows,
    )


def main():
    pure()
    rows = []
    combined = []
    for j, x, y, u in PRINTED:
        t, h, b, n = points(j, x)
        for key, w in [("SD", b), ("SEM", b / np.sqrt(n)), ("unit", np.ones_like(b))]:
            c = curvature(t, w)
            assert (
                abs(sum(c)) < 1e-10
                and abs(c @ t) < 1e-9
                and abs(c @ (t * t) - 2.0) < 1e-7
            )
            leave = [
                curvature(np.delete(t, i), np.delete(w, i)) @ np.delete(h, i)
                for i in range(len(t))
            ]
            z = c @ h
            sd = np.linalg.norm(c * b)
            s = np.linalg.norm(c * b / np.sqrt(n))
            rows.append(
                [
                    int(j),
                    x,
                    key,
                    z,
                    min(leave),
                    max(leave),
                    sum(np.sign(leave) != np.sign(z)),
                    sd,
                    s,
                    z / sd,
                    z / s,
                ]
            )
    save(
        "drop_turns",
        "j xLi weights derivative min max flips scale_sd scale_sem z_sd z_sem",
        rows,
    )
    for key in ("SD", "SEM", "unit"):
        for series in ["K", "Cs", "both"]:
            a = np.array(
                [
                    [z, d, e]
                    for j, x, r, z, lo, hi, f, d, e, _, _ in rows
                    if r == key
                    and (
                        j == 2 and x > 0
                        if series == "K"
                        else j == 4
                        if series == "Cs"
                        else j > 2
                    )
                ]
            )
            for tag, scale in zip(["sd", "sem"], a.T[1:]):
                for rho in [0.0, 0.25, 0.5, 0.75, 1.0]:
                    # Propagated scale of the equal-weight mean, conditional
                    # on a common pairwise correlation between series estimates.
                    width = np.sqrt(
                        (1 - rho) * sum(scale**2) + rho * sum(scale) ** 2
                    ) / len(a)
                    combined.append(
                        [
                            key,
                            series,
                            len(a),
                            tag,
                            rho,
                            np.mean(a[:, 0]),
                            width,
                            np.mean(a[:, 0]) / width,
                        ]
                    )
    save("drop_correlation", "weights set n convention rho mean scale ratio", combined)


if __name__ == "__main__":
    main()
