"""Test a common *entropy* law at the historical low reference."""

import numpy as np
from base28 import R, save
from binary import Edge, inherited
from bench import calc, SCORE_FIELDS
from shell_entropy import finite
from lattice import ELEC, VOL, BORN
import transfer_laws as tr
import heavy_transfer as ht


def capacity(j, x, shape, key):
    if shape == "random":
        return 4 * x * (1 - x)
    if shape == "H":
        return tr.refs(j, x)[0] / tr.refs(j, 0.5)[0]
    if shape == "kernel":
        return capacity(j, x, "H" if key == "coherent" else "stub", key)
    weights = {
        "stub": ht.W,
        "site": ht.Z,
        "sphere": ht.RAD**3,
        "volume": VOL,
        "radius": ht.RAD,
    }
    if shape in ("H_stub", "H_site"):
        return (
            capacity(j, x, "H", key)
            * capacity(j, x, shape.split("_")[1], key)
            / (4 * x * (1 - x))
        )
    a, b = weights[shape][[0, j]]
    return 2 * (a + b) * x * (1 - x) / (a * x + b * (1 - x))


def orientation(j, x, shape, key, mode):
    q = capacity(j, x, shape, key)
    if mode in ("2", "3", "4", "6"):
        return R * np.log(float(mode)) * q
    # Geometric mean of counts or number of independent transverse axes.
    if mode in ("coord", "axes"):
        z = np.sqrt(ht.Z[j] * ht.Z[0])
        return R * np.log(z if mode == "coord" else z - 1) * q
    # Chemical environment of a contact center, shared between the two ends.
    # Uniform three axes, corrected by the entropy difference of selecting
    # a species by access to sites instead of its global concentration.
    if mode.startswith("coord_bias"):
        r = ht.Z[j] / ht.Z[0]
        return (
            R
            * q
            * (np.log(3.0) + (0.5 - x if mode == "coord_bias" else x - 0.5) * np.log(r))
        )
    if mode.startswith("pair_"):
        source = mode.split("_")[1]
        ratio = {
            "volume": VOL,
            "alpha": ELEC,
            "screen": ELEC / BORN,
            "pim": ht.ALPHA + 7.9,
        }[source]
        k = ratio[j] / ratio[0]
        d = finite(x, k, 0) - finite(x, 1 / k, 0)
        return R * (q * np.log(3) + d / 2)
    raise ValueError(mode)


def entropy_model(j, key, shape, mode, middle="carry", ref="SP"):
    t0 = ht.REF[j][0]

    def excess(x):
        g0 = orientation(j, x, shape, key, mode)
        fun = tr.surface(j, x, key)
        g, h, _ = fun(t0)
        dq = g0 - (g - h) / t0

        def at(t):
            a, b, c = fun(t)
            return a + t * dq, b, c

        return at

    return Edge(j, "_".join((key, shape, mode)), excess, ref, middle)


def main():
    def cases():
        for shape in (
            "random",
            "H",
            "stub",
            "site",
            "sphere",
            "radius",
            "volume",
            "H_stub",
            "H_site",
        ):
            for mode in (
                "2",
                "3",
                "4",
                "6",
                "coord",
                "axes",
                "coord_bias",
                "coord_bias_inv",
                "pair_volume",
                "pair_pim",
                "pair_alpha",
                "pair_screen",
            ):
                yield shape, mode

    rows = []
    tests = []
    t = np.arange(710.0, 1361, 10.0)
    x = np.arange(1, 200) / 200
    for j in (3, 4):
        for key in ("coherent", "trace"):
            base = inherited(j, key, "base")
            curv = base.probe(x)(t[:, None], True)[3]
            f = (curv / t[:, None]).min(axis=0)
            g0 = base.excess(np.array(0.5))(ht.REF[j][0])[0]
            for shape, mode in cases():
                e = entropy_model(j, key, shape, mode)
                step = 0.0002
                z = x[:, None] + np.arange(-2, 3) * step
                tb = ht.REF[j][0]
                q = (e.excess(z)(tb)[0] - base.excess(z)(tb)[0]) / tb
                c = (
                    -q[:, 0] + 16 * q[:, 1] - 30 * q[:, 2] + 16 * q[:, 3] - q[:, 4]
                ) / (12 * step**2)
                k = ((f + c) * x * (1 - x) / R).min()
                ge = e.excess(np.array(0.5))(tb)[0]
                deficit = orientation(j, np.array(0.5), shape, key, mode)
                assert abs(ge - g0 - e.shift() * tb) < 1e-6
                prefix = [j, key, shape, mode, deficit, ge - g0, k]
                try:
                    a, b = calc(e)
                except ValueError as ex:
                    if ex.args[0][0] != "outside bracket":
                        raise
                    tests.append(prefix + ["outside", np.nan, np.nan, np.nan])
                    continue
                low = min(r[9] for r in b)
                status = "check" if low > 0 and k > 0 else "reject"
                tests.append(
                    prefix + [status, low, min(r[5] for r in b), max(r[5] for r in b)]
                )
                for r in a:
                    rows.append(prefix + [status] + r)
    head = "j law shape mode deficit equimolar_shift kmin status "
    save("axis_checks", head + "latent Tmin Tmax", tests)
    save("axis", head + SCORE_FIELDS, rows)


if __name__ == "__main__":
    main()
