"""Conditions on the CsF chemical potential from a single transpiration point.

Use the metastable pure liquid as standard, 1 bar ideal gas. Only the
CsF monomer and (CsF)2 dimer participate in the sensitivity. This is
neither a full speciation calculation nor a prediction of transport.
"""

import numpy as np
from base28 import save, R
from phase_reference import increments, absolute
from assembly import pair, fields

T = 900.0
P = 0.520
W = 0.018
U = 0.043
HOST = np.array([0.465, 0.115, 0.420])

# Table 1. Two interpretations of the overlapping Cp intervals.
GAS = [
    (
        -366200.0,
        243.21,
        [
            (298.15, 36.758, 0.001555, -123050.0),
            (392.0, 37.207, 7.9166e-4, -146080.0),
            (567.0, 37.379, 5.9e-4, -164480.0),
            (982.0, 37.414, 5.66e-4, -175820.0),
        ],
    ),
    (
        -893750.0,
        354.1,
        [
            (298.15, 82.793, 4.96e-4, -271360.0),
            (440.0, 83.089, 4.638e-5, -290470.0),
            (838.0, 83.142, 9.575e-7, -300490.0),
            (2500.0, 83.129, 3.415e-6, -258430.0),
            (3603.0, 83.142, 3.6776e-7, -283300.0),
        ],
    ),
]


def vapor(i, t, protocol):
    h, s, c = GAS[i]
    if protocol == "first":
        c = c[:1]
    elif protocol != "piecewise":
        raise ValueError(protocol)
    for j, (start, a, b, d) in enumerate(c):
        if t <= start:
            break
        end = t if j + 1 == len(c) else min(t, c[j + 1][0])
        dh, ds, _ = increments(end, start, a, b, d, 0.0, 0.0)
        h += dh
        s += ds
    return h - t * s


def pure(t, protocol="piecewise"):
    if protocol == "thesis":
        assert t == T
        # A separate published pure monomer reference, for scale only.
        return np.array([36.0, 0.0])
    g = absolute("Cs_l", t)[0]
    return 1.0e5 * np.exp(
        [(k * g - vapor(k - 1, t, protocol)) / (R * t) for k in (1, 2)]
    )


def infer(p=P, protocol="piecewise", mult=2):
    a, b = pure(T, protocol)
    act = 2 * p / (a + np.sqrt(a * a + 4 * mult * b * p))
    gamma = act / U
    return act, gamma, R * T * np.log(gamma)


def experiment():
    for pr in ("piecewise", "first", "thesis"):
        a, b = pure(T, pr)
        for m in (0, 1, 2):
            if pr == "thesis" and m != 0:
                continue
            for w in (-1, 0, 1):
                p = P + w * W
                yield pr, m, a, b, w, p, *infer(p, pr, m)


def feed(c, host=HOST):
    c = np.asarray(c)
    return np.concatenate(((1 - c[..., None]) * host, c[..., None]), axis=-1)


def parts(m):
    x = feed(U)
    z = []
    for k in m.edges:
        a, b, h = pair(m, k, x, False)
        z.append((fields(m, T) @ (a + b[:, -1] - b @ x))[0])
    s = m.build(x)
    if hasattr(s, "chain"):
        # Correct the isolated Li–K term in the pair decomposition after replacing it.
        v, g, k = s.chain.calc(T)
        old, grad, _ = pair(m, "LK", x, False)
        from base27 import CENTRAL

        prev = (CENTRAL[0] + fields(m, T)[0, 2]) * (old[2] + grad[2, -1] - grad[2] @ x)
        z[m.edges.index("LK")] += v[0] + g[0, -1] - g[0] @ x - prev
    mu, h, c = s.partials(T)[:, -1]
    assert abs(sum(z) - mu) < 1.0e-7
    return mu, h, c, z


def compare(m):
    mu, h, c, z = parts(m)
    gamma = np.exp(mu / (R * T))
    a, b = pure(T)
    v = gamma * U
    m1 = a * v
    m2 = b * v * v
    pred = m1 + 2 * m2
    return [
        *z,
        mu,
        h,
        c,
        gamma,
        m1,
        m2,
        m1 + m2,
        pred,
        pred / P,
        (pred - P) / W,
        mu - infer()[2],
        mu - infer(P + W)[2],
    ]


if __name__ == "__main__":
    save(
        "pressure_target",
        "protocol n_dimer P1 P2 widths observed activity gamma mu_excess",
        experiment(),
    )
