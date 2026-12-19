"""Independently check the two reviews against the frozen Study 39 implementation.

Run with python review_checks.py. Archived model energies are J/mol salt.
The integer-weight tests use rational nominal mole fractions. Computed energies
and zeros use floating-point arithmetic. No model coefficients are estimated.
"""

import csv
from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
base = HERE / "mathematical-thermodynamics"
if not base.exists():
    base = HERE.parent / "mathematical-thermodynamics"
sys.path.insert(0, str(base / "solids39"))
from equilibrium import DATA, MODEL, R, OPS, correction, drives, states  # noqa: E402

s, a = "LKR", "F"
lo, hi = F("704.15"), F("724.15")
A, B = [
    tuple(F(int(p), 1000) for p in feed) for feed in ((400, 325, 275), (500, 240, 260))
]
X, Y = [(F(i, 100), F(j, 100), F(1, 4)) for i, j in ((45, 30), (48, 27))]
eL, eK, eR = np.eye(3, dtype=int).tolist()
v, lam = F(10461, 20120), F(2475, 2012)


def real(x):
    return np.array(x, dtype=float)


def quartic(x):
    return np.array(x, dtype=object) * (6 * x[0] * x[1] * x[2])


def projected(x, y):
    # Directional derivative of n*g(n_i/n) along the trial composition y.
    assert sum(y) == sum(x) == 1
    return quartic(x) * (sum(p / q for p, q in zip(y, x)) - 3) + (
        6 * x[0] * x[1] * x[2] * np.array(y, dtype=object)
    )


def exact_weights(rows):
    # w^T rows = 0, sum(w) = 1, by exact Gauss-Jordan elimination.
    n = len(rows)
    m = np.array(
        [list(r) + [F(0)] for r in zip(*rows)] + [[F(1)] * (n + 1)], dtype=object
    )
    for j in range(n):
        k = next(i for i in range(j, n) if m[i, j])
        m[[k, j]] = m[[j, k]]
        m[j] /= m[j, j]
        for i in range(n):
            if i != j:
                m[i] -= m[i, j] * m[j]
    w = m[:, -1]
    assert min(w) > 0 and sum(w) == 1 and all(t == 0 for t in w @ np.array(rows))
    return w


def raw_mu(x, t):
    return MODEL(s, a, real(x), float(t))


def pure(x, t):
    d = drives(s, a, raw_mu(x, t), float(t))
    return np.array([d[k] for k in s])


def solid(r, t, W):
    # Partial molar mixing energies in the K,Rb solid, relative to pure crystals.
    r, t = float(r), float(t)
    z = r * (1 - r)
    c = 0 if W == 2500 else 16 * R * np.log(1.5) * (t - 1098)
    g = R * t * (r * np.log(r) + (1 - r) * np.log1p(-r)) + 2500 * z + c * z * z
    gp = R * t * np.log(r / (1 - r)) + (1 - 2 * r) * (2500 + 2 * c * z)
    return np.array([0.0, g - r * gp, g + (1 - r) * gp])


def upper(t, r, W):
    y = np.array([0.0, 1 - float(r), float(r)])
    return y @ (pure(A, t) - solid(r, t, W))


def dry(W, b, low):
    # Check a supporting plane attaining the all-solid minimum at b.
    p = solid(b[2] / (1 - b[0]), low, W) - np.array(
        [drives(s, a, np.zeros(3), float(low))[k] for k in s]
    )
    q = states(s, a, p, float(low), W)
    assert max(d for d, _ in q.values()) < 1e-7
    assert max(abs(q[k][0]) for k in ("L", "K+R")) < 1e-7
    assert np.allclose(
        float(b[0]) * q["L"][1] + float(1 - b[0]) * q["K+R"][1],
        real(b),
        atol=1e-10,
        rtol=0,
    )
    return p


def verify():
    directions = np.array([[0, 1], [-1, -1], [1, -1]], dtype=object)
    for i, x in ((523, A), (517, B)):
        assert np.allclose(real(x), DATA[i].x, atol=1e-14, rtol=0)
        u = correction(s, a, real(x), OPS)[0]
        for j, ej in enumerate((eL, eK, eR)):
            assert abs(float((projected(x, ej) @ directions)[0]) - u[j]) < 1e-13

            # Cross-check the gradient with centered differences in mole numbers.
            def total(eps):
                n = real(x) + eps * np.array(ej)
                return n.sum() * real(quartic(n / n.sum()))

            assert (
                np.max(
                    abs((total(1e-6) - total(-1e-6)) / 2e-6 - real(projected(x, ej)))
                )
                < 1e-9
            )
    r0 = F(957, 1880)
    two = [projected(A, (0, 1 - v, v)), projected(B, eL)]
    assert all(c == 0 for c in (two[0] + lam * two[1]) @ directions)
    alt = [
        p @ directions
        for p in (projected(A, (0, 1 - r0, r0)), two[1], projected(B, eR))
    ]
    w3 = exact_weights(alt)
    w4 = exact_weights(
        [
            hi * projected(A, (0, F(1, 2), F(1, 2))),
            hi * two[1],
            -lo * quartic(X),
            -lo * quartic(Y),
        ]
    )
    print("Three-trial weights", real(w3), "Four-trial weights", real(w4))
    low = F("703.15")
    wA = exact_weights(
        [
            hi * projected(A, (0, F(1, 2), F(1, 2))),
            hi * two[1],
            -low * quartic(X),
            -low * quartic(Y),
        ]
    )
    print("Four-trial weights for 523 dry", real(wA))
    for W in (2500.0, "collective"):

        def combined(t):
            return upper(t, v, W) + float(lam) * pure(B, t)[0]

        root = brentq(combined, float(hi), 800.0)
        assert combined(float(hi)) > 0 and combined(root - 0.00001) > 0
        pB, pA = dry(W, B, lo), dry(W, A, low)
        vals = [
            upper(hi, 0.5, W),
            pure(B, hi)[0],
            *[real(x) @ (pB - raw_mu(x, lo)) for x in (X, Y)],
        ]
        valsA = vals[:2] + [real(x) @ (pA - raw_mu(x, low)) for x in (X, Y)]
        marginA = float(real(wA) @ valsA)
        assert marginA > 0
        dHA = marginA / ((1 - float(low / hi)) * sum(real(wA[2:])))
        # Rescaling upper weights by low/hi cancels the energy (rather than
        # the entropy) columns and isolates a weighted mean entropy constraint.
        wE = real(wA) * np.array([float(low / hi)] * 2 + [1.0] * 2)
        wE /= wE.sum()
        en_margin = wE @ valsA
        dS = en_margin / (float(hi - low) * sum(wE[2:]))
        assert en_margin > 0
        margin = float(real(w4) @ vals)
        necessary_H = margin / ((1 - float(lo / hi)) * sum(real(w4[2:])))
        alt_margin = real(w3) @ [upper(hi, r0, W), *pure(B, hi)[[0, 2]]]
        assert min(alt_margin, margin) > 0

        # Numerical endpoint and grid check of the independent reaction bound.
        def required(t):
            d = drives(s, a, np.zeros(3), t)
            return d["L"] + d["R"] - 2 * d["LR"]

        grid = np.linspace(703.15, 723.15, 201)
        req = min(map(required, grid))
        allowed = max(solid(11 / 24, t, W)[2] for t in grid)
        assert allowed < req
        yield dict(
            solid=W,
            trial523=upper(hi, v, W),
            Li517=vals[1],
            weighted_drive=combined(hi),
            max_drive_lower=combined(hi) / (1 + float(lam)),
            zero_K=root,
            error_floor_K=root - DATA[517].t,
            alternate_lower=alt_margin,
            equimolar523=vals[0],
            dry_X=vals[2],
            dry_Y=vals[3],
            quartic_lower=margin,
            required_dH_Jmol=necessary_H,
            dry523_X=valsA[2],
            dry523_Y=valsA[3],
            quartic523_lower=marginA,
            required523_dH_Jmol=dHA,
            energy523_lower=en_margin,
            required523_dS_JmolK=dS,
            required_Rb_min_grid=req,
            possible_Rb_max_grid=allowed,
        )


def control():
    for i, x, low in [(523, A, F("703.15")), (517, B, lo)]:
        b = real(x)
        prod = 6 * np.prod(b)
        u = prod * (1 / b - 2)

        def largest(t):
            m = raw_mu(x, t) - R * t * np.log(2) * u
            return max(d for d, y in states(s, a, m, t).values())

        t = brentq(largest, 680.0, 800.0)
        gap = b @ (dry(2500.0, x, low) - raw_mu(x, low))
        new_gap = gap + R * float(low) * np.log(2) * prod
        assert abs(t - DATA[i].t) < 10 and new_gap > 0
        yield dict(
            id=i,
            liquidus_root_K=t,
            dry_minus_feed_Jmol=gap,
            control_dry_minus_feed_Jmol=new_gap,
        )


if __name__ == "__main__":
    rows = list(verify())
    with (HERE / "review_checks.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    controls = list(control())
    with (HERE / "control.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=controls[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(controls)
    for row in rows + controls:
        print(row)
