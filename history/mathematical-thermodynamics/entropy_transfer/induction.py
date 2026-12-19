"""Frozen thermodynamic mechanisms and transfer amplitudes.

There are no measured residuals in this file.
"""

import numpy as np
from functools import lru_cache
from base28 import R, save
from binary import Edge
from lattice import ELEC, BORN, EPS, VOL
from shell_entropy import Mechanism, DESCRIPTORS
from base27 import CENTRAL
from cages import spin_limit
from orientation import capacity
import transfer_laws as tr
import heavy_transfer as ht

# Reuse the two archived alternatives from microscopic/predict.py.
HR = 669.9371062305663
JR = 1735.436769870393
LI = 1121.3459511275935
CUBIC = VOL[:5] ** (1 / 3)
MELT = np.array([LI, 1269.01774101358, tr.TMK, tr.TM[3], tr.TM[4]])


def proxies():
    r = ht.RAD
    f = ht.ALPHA / r**4
    o = (ELEC - ELEC[0]) / r**4
    for name, q in [
        ("pim", f),
        ("crystal", o),
        ("distance", (ELEC - ELEC[0]) / CUBIC**4),
    ]:
        for k, z in [
            ("bare", 1.0),
            ("Z", BORN),
            ("energy", BORN / np.sqrt(EPS)),
            ("screen", BORN / EPS),
        ]:
            yield name + "_" + k, q * z * z
    yield "local_field", f * ((EPS + 2) / (3 * EPS)) ** 2
    yield "restore", BORN**2 / (EPS * VOL[:5])
    yield "full", ELEC / r**4
    yield "spring", DESCRIPTORS["rms"]
    yield "geometric", DESCRIPTORS["geo"]
    yield "size", ht.RAD
    yield "density", VOL[:5]
    yield "PIM_sqrt", np.sqrt(ht.ALPHA)


def amplitude(q):
    a = (q - q[0]) ** 2 * ht.W / (ht.W + ht.W[0])
    return a / a[2]


Q = dict(proxies())
AMP = {name: amplitude(q) for name, q in Q.items()}
AMP["common"] = np.ones(5)
np.testing.assert_allclose(AMP["pim_bare"], tr.IND)


def rotor(t):
    """Mean-field classical unit vector, global stable branch for h>0."""
    t = np.asarray(t)
    m = 0.50 + 0 * t
    for _ in range(16):
        y = (HR + JR * m) / t
        v = 1 / y**2 - 1 / np.sinh(y) ** 2
        dm = (m - 1 / np.tanh(y) + 1 / y) / (1 - v * JR / t)
        m = m - dm
        if np.max(abs(dm)) < 1.0e-13:
            break
    if np.max(abs(dm)) > 1.0e-10 or np.min(1 - v * JR / t) < 0:
        raise ValueError("rotor")
    g = R * (JR * m * m / 2 - t * np.log(np.sinh(y) / y))
    h = -R * (HR * m + 0.5 * JR * m * m)
    c = R * y**2 * v / (1 - JR * v / t)
    return np.stack([g, h, c])


def core(key, t):
    if key == "rotor":
        return rotor(t)
    if key == "axis":
        return np.array(tr.core(3, np.asarray(0.5), t, "coherent"))
    if key == "spin":
        _, h, J = CENTRAL
        m, y, v, s = spin_limit(t, h, J)
        return np.stack(
            [
                R * (0.5 * J * m * m - t * np.log(np.cosh(y))),
                -R * (h * m + 0.5 * J * m * m),
                R * v * y**2 / s,
            ]
        )
    if key in ("triple", "two_axis"):
        a = 1 / 3 if key == "triple" else 2 / 3
        return a * core("axis", t) + (1 - a) * core("rotor", t)
    raise ValueError(key)


def scale(j, name):
    if not isinstance(name, str):
        return float(name)
    if name == "fixed":
        return 1.0
    ratio = MELT[j] / MELT[2]
    if name == "melt":
        return ratio
    if name == "pair":
        return np.sqrt(ratio)
    if name == "harmonic":
        return (1 / LI + 1 / MELT[2]) / (1 / LI + 1 / MELT[j])
    if name == "force":
        return np.sqrt(DESCRIPTORS["rms"][j] / DESCRIPTORS["rms"][2])
    raise ValueError(name)


def thermo(j, key, t, energy="fixed"):
    s = scale(j, energy)
    y = core(key, t / s)
    y[:2] *= s
    return y


@lru_cache(None)
def pivots(j, key, energy):
    tb, th = ht.REF[j]
    return thermo(j, key, tb, energy)[0], thermo(j, key, th, energy)[1]


def strength(amp, j):
    return AMP[amp][j] if isinstance(amp, str) else float(amp)


def local(j, x, key, amp, energy, shape):
    """Entropy inherited on Rb, scaled local compensation at the pure limits."""
    a = strength(amp, j) * capacity(j, x, shape, key)
    g0, h0 = pivots(j, key, energy)
    tb = ht.REF[j][0]

    def q(t):
        return (g0 - h0) / tb - (thermo(j, key, t, energy)[0] - h0) / t

    return (1 - 2 * x) ** 2 * a * (x * q(LI) + (1 - x) * q(MELT[j]))


def surface(
    j, x, key, amp, energy="fixed", shape="H", entropy="pim_trans", hold="local"
):
    tb, th = ht.REF[j]
    h, s = tr.refs(j, x)
    a = strength(amp, j) * capacity(j, x, shape, key)
    g0, h0 = pivots(j, key, energy)
    if j == 3:
        if hold == "local":
            s = s + local(j, x, key, amp, energy, shape)
        elif hold == "full":
            pass
        elif hold == "drop":
            s = 0 * x
        elif hold == "mass":
            s = s + local(j, x, key, amp, energy, shape) * 4 * x * (1 - x)
        elif callable(hold):
            s = s + hold(j, x, key, amp, energy, shape)
        else:
            raise ValueError(hold)
    elif entropy != "none":
        if isinstance(entropy, str):
            d, mode = entropy.split("_")
            entropy = Mechanism(d, mode)
        s = s + entropy.value(0, j, x)
    offset = s - a * (g0 - h0) / tb

    def at(t):
        g, b, c = thermo(j, key, t, energy)
        return h + t * offset + a * (g - h0), h + a * (b - h0), a * c

    return at


def make(
    j,
    key="axis",
    amp="pim_bare",
    energy="fixed",
    shape="H",
    entropy="pim_trans",
    hold="local",
    ref="SP",
    middle="carry",
):
    def fn(x):
        return surface(j, x, key, amp, energy, shape, entropy, hold)

    desc = entropy if isinstance(entropy, str) else entropy.title
    return Edge(
        j,
        "_".join([key, str(amp), str(energy), shape, desc if j == 4 else str(hold)]),
        fn,
        ref,
        middle,
    )


def main():
    save(
        "amplitudes",
        "name j q scale",
        [
            [k, j, Q[k][j] if k != "common" else "", v[j]]
            for k, v in AMP.items()
            for j in range(1, 5)
        ],
    )
    save(
        "thermal_scales",
        "name j ratio",
        [
            [name, j, scale(j, name)]
            for name in ("fixed", "melt", "pair", "harmonic", "force")
            for j in range(1, 5)
        ],
    )


if __name__ == "__main__":
    main()
