"""Temperature and phase-amount diagnostics for a two-solid minimum."""

import numpy as np
from context42 import OUT, read, save, fmt, R
from lattice42 import MODELS, pure, last, ge
from certify42 import vec
from scipy.special import xlogy
from scipy.optimize import brentq
from chloride_phase42 import coeff


def solid_g(y, t, W):
    return -pure("LNK", t) @ y + ge(y, t, W)[0] + R * t * xlogy(y, y).sum()


def heat(y, t, W):
    dt = 0.002
    return solid_g(y, t, W) - t * (solid_g(y, t + dt, W) - solid_g(y, t - dt, W)) / (
        2 * dt
    )


def liquid(name, x, t):
    law = MODELS[name]
    return law.state("LNK", "Cl", x, t)


def neighborhoods():
    import direction42  # noqa:F401

    rows = []
    for q in (
        read(OUT / "soft_rx.csv")
        + read(OUT / "shared_reactions.csv")
        + read(OUT / "directed_reactions.csv")
        + read(OUT / "tri_reactions.csv")
    ):
        name = q["name"]
        W = int(q["W"])
        t = float(q["t"])
        if int(q["valid"]) == 0:
            continue
        x = vec(q["x"])
        x /= x.sum()
        y = np.array([vec(v) for v in q["Y"].split("|")])
        weights = vec(q["w"])
        st = liquid(name, x, t)
        H = st.enthalpy - sum(a * heat(z, t, W) for z, a in zip(y, weights))
        delta = []
        for n in range(24):
            a = n * np.pi / 12
            direction = np.array([np.cos(a), np.sin(a), -np.cos(a) - np.sin(a)])
            d = direction / np.linalg.norm(direction)
            z = x + 0.002 * d
            val, k = last(name, "LNK", z, W)
            delta.append(val - t)
        # For a negative amount, construct the direction that decreases
        # every solid drive, using a basis of the two positive phases.
        neg = q["case"] == "triple"
        B = np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, -1.0]])
        metric = st.h + np.diag(R * t / x)
        slope = (y - x) @ metric @ B
        special = 0.0
        bowl = ""
        if neg:
            assert sum(weights < 0) == 1
            d = B @ np.linalg.solve(slope[weights > 0], -np.ones(2))
            d /= np.linalg.norm(d)
            assert max(slope @ d[:2]) < 0
            special = last(name, "LNK", x + 0.0002 * d, W)[0] - t
            assert special < 0, (name, W, special)
        else:
            # Along the common two-solid trough the weighted first derivative
            # is zero. Include the response of each minimizing crystal.
            L = B.T @ metric @ B
            z = (y[0] - y[1]) @ metric @ B
            direction = np.array([-z[1], z[0]])
            direction /= np.linalg.norm(B @ direction)
            F = sum(
                k * np.linalg.inv(B.T @ (ge(v, t, W)[2] + np.diag(R * t / v)) @ B)
                for k, v in zip(weights, y)
            )
            bowl = direction @ (L @ F @ L - L) @ direction * t / H
            assert bowl > 0
            assert min(delta) > 0, (name, W, min(delta))
            assert min(weights) > 0 and np.max(abs(weights @ slope)) < 1e-5
        rows.append(
            dict(
                model=name,
                W=W,
                case=q["case"],
                T=t,
                x=fmt(x),
                w=fmt(weights),
                H=H,
                entropy=H / t,
                trough_second=bowl,
                descent=special,
                lowest_shift=min(delta),
                highest_shift=max(delta),
                lower=sum(w < 0 for w in delta),
            )
        )
        assert H > 0
    save(OUT / "reaction_check.csv", rows)
    print(len(rows), min(q["H"] for q in rows))


def critical():
    rows = []
    for k in ["Lu", "base"]:
        a, b = coeff("L", 600, k)

        def f(x):
            return (2 * x - 1) * (2 * (a - b) + 6 * b * x) / (x * (1 - x)) - 6 * b

        x = brentq(f, 0.1, 0.5)
        t = (2 * (a - b) + 6 * b * x) * x * (1 - x) / R
        rows.append(dict(solid=k, t=t, xNa=x))
    save(OUT / "critical.csv", rows)


if __name__ == "__main__":
    critical()
    neighborhoods()
