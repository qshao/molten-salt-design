"""Vector implementation on the binary edge for all previous sensitivity cases."""

import numpy as np
from probe import R, scenarios, observations
from population import DENSITY, MEAN, ETA, TSTAR, P, CENTER, CASES, FIXED
from sharing import thermal, fusion
from intervals import save

PAIR = [0, 2]


def site(theta):
    v = P[PAIR] * np.exp(theta[..., None] * CENTER[PAIR])
    s = v.sum(axis=-1)
    return MEAN[PAIR] + (v * CENTER[PAIR]).sum(axis=-1) / s, np.log(s)


def binary(x, t, model, pars):
    g, h = thermal(t, 1.0, "contact", pars)[:2]
    xx = np.stack((x, 1 - x), axis=-1)
    z0 = MEAN[PAIR]
    e = model.gap[PAIR]
    a, b = DENSITY[PAIR].T
    theta0 = e * (1 / TSTAR - 1 / np.asarray(t)[..., None])
    if model.path == "density":
        zref = z0 * (a - b * np.asarray(t)[..., None]) / (a - b * TSTAR)
    else:
        zref, l0 = site(theta0)
    z = zref
    theta = theta0
    for k in range(50):
        w = (model.scale[PAIR] * z) ** ETA
        d = (xx * w).sum(axis=-1)
        rho = 2 * x * (1 - x) * w.sum(axis=-1) / d
        f = rho * g
        cost = (2 * g[..., None] * xx[..., ::-1] - f[..., None]) / d[..., None]
        p = ETA * w / z
        if not model.relax:
            break
        nxt = theta0 - cost * p / (R * np.asarray(t)[..., None])
        if abs(nxt - theta).max() < 1e-13:
            break
        theta = nxt
        z, logz = site(theta)
    else:
        raise ArithmeticError("Population response failed")
    mu = w * cost + 2 * g[..., None] * (w * xx)[..., ::-1] / d[..., None]
    ent = rho * h
    if model.relax:
        _, logz = site(theta)
        kl = (theta - theta0) * (z - MEAN[PAIR]) - (logz - l0)
        mu += R * np.asarray(t)[..., None] * kl
        ent += R * (xx * e * (z - zref)).sum(axis=-1)
    elif model.path != "constant":
        if model.path == "density":
            dz = -z0 * b * np.asarray(t)[..., None] / (a - b * TSTAR)
        else:
            v = P[PAIR] * np.exp(theta[..., None] * CENTER[PAIR])
            var = (v * (CENTER[PAIR] - (z - MEAN[PAIR])[..., None]) ** 2).sum(axis=-1) / v.sum(
                axis=-1
            )
            dz = var * e / np.asarray(t)[..., None]
        ent -= (xx * p * cost * dz).sum(axis=-1)
    return ent, mu


def liquidus(x, model, pars):
    def fn(t):
        mu = binary(x, t, model, pars)[1]
        li, k = fusion(t)
        return np.maximum(
            li + mu[..., 0] + R * t * np.log(x), k + mu[..., 1] + R * t * np.log1p(-x)
        )

    lo, hi = 732.0, 1360.0
    assert np.all(fn(lo) > 0) and np.all(fn(hi) < 0)
    for _ in range(35):
        mid = (lo + hi) / 2
        low = fn(mid) > 0
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    return (lo + hi) / 2


def measure(m, pars):
    all_r = []
    scaled = []
    groups = {}
    for name, (x, t, y, b) in observations().items():
        if name == "liquidus":
            r = liquidus(x, m, pars) - y
        else:
            r = binary(x, t[0], m, pars)[0] - y
            all_r.append(r)
            ok = np.isfinite(b)
            scaled.append(r[:, ok] / b[ok])
            groups[name + "_scaled"] = scaled[-1]
        groups[name] = r
    groups["pooled"] = np.column_stack(all_r)
    groups["scaled"] = np.column_stack(scaled)
    for k, v in groups.items():
        yield (
            k,
            np.sqrt(np.mean(v * v, axis=1)),
            abs(v).max(axis=1),
            np.sum(abs(v) <= 1, axis=1) if "scaled" in k else np.full(len(v), np.nan),
        )


def run():
    ids, params = scenarios()
    baseline = {}
    rows = []
    summary = []
    joint = []
    for m in CASES:
        wins = {}
        for k, r, w, u in measure(m, params):
            if m == FIXED:
                baseline[k] = (r, w, u)
            r0, w0, u0 = baseline[k]
            er, ew = r - r0, w - w0
            a, b = (er < -1e-9), (ew < -1e-9)
            both = a & b
            wins[k] = both
            rows.extend([[m.name, k, *ij, *vals] for ij, *vals in zip(ids, r, w, u, er, ew)])
            summary.append(
                [
                    m.name,
                    k,
                    len(ids),
                    r[220],
                    w[220],
                    np.median(er),
                    np.median(ew),
                    a.sum(),
                    b.sum(),
                    both.sum(),
                    (u > u0).sum() if "scaled" in k else "",
                    np.median(u) if "scaled" in k else "",
                ]
            )
        joint.append(
            [
                m.name,
                sum(wins["pooled"] & wins["scaled"]),
                sum(wins["pooled"] & wins["liquidus"]),
                sum(wins["scaled"] & wins["liquidus"]),
                sum(wins["pooled"] & wins["scaled"] & wins["liquidus"]),
                sum(wins["H1121"] & wins["H1176"] & wins["H1360"]),
            ]
        )
    save("scenarios", "model source i j rms worst inside delta_rms delta_worst", rows)
    save(
        "scenario_summary",
        "model source n central_rms central_worst median_delta_rms median_delta_worst win_rms win_worst win_both more_inside median_inside",
        summary,
    )
    save(
        "joint", "model pooled_scaled pooled_phase scaled_phase pooled_scaled_phase three_T", joint
    )


if __name__ == "__main__":
    run()
