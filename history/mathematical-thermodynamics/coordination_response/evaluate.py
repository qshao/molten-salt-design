"""Vectorized independent implementation of H and chemical potentials for the scenario tests.

At each x, the last axis is Li,Na,K. All quantities use SI molar units.
Each study uses exactly the same thermal parameters in every alternative.
"""

import numpy as np
from probe import R, FLINAK, LI_NA, NA_K
from population import ETA, BASE, GAP, DENSITY, MEAN, P, CENTER, SUPPORT, TSTAR
from environment import Environment, order, spin_limit, ANCHOR_T
from sharing import thermal


def avg(a, b):
    return (a * b).sum(axis=-1)


def tilt(t, model):
    code = model.base.path if isinstance(model, Environment) else model.path
    if code == "constant":
        return BASE**ETA, np.zeros(3)
    if code == "density":
        a, b = DENSITY.T
        u = np.asarray(t)[..., None]
        z = BASE * (a - b * u) / (a - b * TSTAR)
        return z**ETA, -ETA * z**ETA * b * u / (a - b * u)
    if code != "tilt":
        raise ValueError(code)
    u = np.asarray(t)[..., None]
    p = P * np.exp((GAP * (1 / TSTAR - 1 / u))[..., None] * CENTER)
    p /= p.sum(axis=-1, keepdims=True)
    z = avg(p, SUPPORT)
    v = avg(p, (SUPPORT - z[..., None]) ** 2)
    w = (BASE * z / MEAN) ** ETA
    return w, ETA * w * (GAP / u) * v / z


def probability(x, t, w, dw, model):
    """Availability relative to the equimolar binary. Output value, log slope and partials."""
    gt = GAP if model.sampling != "frozen" else GAP * 0
    u = np.asarray(t)[..., None]
    pa = []
    for i in [0, 2]:
        idx = P[i] > 0
        n = SUPPORT[idx]
        v = n - 1 - int(model.extra_pair)
        a = P[i, idx] * np.exp(gt[i] * (1 / TSTAR - 1 / u) * CENTER[i, idx])
        if model.sampling != "center":
            a = a * n
        a = a / a.sum(axis=-1, keepdims=True)
        b = a * (n - avg(a, n)[..., None]) * gt[i] / u
        pa.append((v, a, b))

    def gen(y):
        r = 1.0
        g = d = 0.0
        for n, p, q in pa:
            a = y[..., None] ** (n - 1)
            z = avg(p, a) * y
            g, d = r * avg(q, a) * y + g * z, r * avg(p * n, a) + d * z
            r = r * z
        return r, g, d

    if model.labels != "weighted":
        w, dw = np.ones(3), np.zeros(3)
    total = avg(x, w)
    p = x * w / total[..., None]
    dp = (x * dw - p * avg(x, dw)[..., None]) / total[..., None]
    lo = w[..., 0] / (w[..., 0] + w[..., 2])
    rate = lo * (1 - lo) * (dw[..., 0] / w[..., 0] - dw[..., 2] / w[..., 2])
    u, du, d0 = gen(lo)
    v, dv, d1 = gen(1 - lo)
    norm = 1 - u - v
    dnorm = -du - dv + (d1 - d0) * rate
    a, b, k = np.moveaxis(p, -1, 0)
    if model.labels == "Na_bridge":
        a, k, b = a + b / 2, k + b / 2, np.zeros_like(b)
    y, y1, y2 = gen(1 - a)
    z, z1, z2 = gen(1 - k)
    if model.rule == "additive":
        value = 2 - y - z
        first = -y1 - z1
        norm = norm + 1
        middle = np.zeros_like(y2)
    else:
        e, e1, middle = gen(b)
        value = 1 - y - z + e
        first = -y1 - z1 + e1
    if model.labels == "Na_bridge":
        middle = (y2 + z2) / 2
    grad = np.stack([y2, middle, z2], axis=-1)
    coeff = value / norm
    cp = (first + avg(grad, dp) - coeff * dnorm) / norm
    grad = (grad - avg(p, grad)[..., None]) * w / (total * norm)[..., None]
    if model.rule == "rms_field":
        coeff = np.sqrt((1 + coeff) / 2)
        cp = cp / (4 * coeff)
        grad = grad / (4 * coeff[..., None])
    return coeff, cp, grad


def interaction(x, t, params, model, prepared=None):
    u, h, j = params
    g, e = thermal(t, 1.0, "contact", params)[:2]
    w, dw = tilt(t, model)
    grad = np.zeros_like(x)
    if isinstance(model, Environment):
        r, dr, q = probability(x, t, w, dw, model)
        f, ent, _ = order(t, params)
        if model.rule in ("field", "rms_field", "additive"):
            b = h * r
            m, y, v, d = spin_limit(t, b, j)
            new = R * (j * m * m / 2 - t * np.log(np.cosh(y)))
            energy = -R * (b * m + j * m * m / 2)
            g = g + new - f
            e = e + energy - ent + R * h * dr * m
            grad = -(R * h * m)[..., None] * q
        elif model.rule == "partition":
            a = np.expm1(f / (R * t))
            b = 1 - (r - 1) * a
            g = g - R * t * np.log(b)
            e = e + ((r - 1) * (a + 1) * ent - R * t * dr * a) / b
            grad = (R * t * a / b)[..., None] * q
        else:
            g = g + (r - 1) * f
            e = e + (r - 1) * ent - f * dr
            grad = f[..., None] * q
        if model.anchored:
            if prepared is None:
                prepared = anchor(x, params, model)
            old_g, old_grad = prepared
            g = g - old_g * (t / ANCHOR_T)
            grad = grad - old_grad * (np.asarray(t)[..., None] / ANCHOR_T)
    return w, dw, g, e, grad


def anchor(x, params, model):
    from dataclasses import replace

    if isinstance(model, Environment) and model.anchored:
        _, _, g, _, grad = interaction(x, ANCHOR_T, params, replace(model, anchored=False))
        return g - thermal(ANCHOR_T, 1.0, "contact", params)[0], grad


def value(x, t, params, model, prepared=None):
    w, dw, g, e, grad = interaction(x, t, params, model, prepared)
    d = avg(w, x)
    td = avg(dw, x) / d
    ent = 0.0
    mu = 0.0
    for i, j, p in [(0, 1, LI_NA), (0, 2, None), (1, 2, NA_K)]:
        if p is not None:
            h = p.u + (p.c or 0.0) * (t - 1000)
            a = h - t * (p.s + (p.c or 0.0) * np.log(t / 1000))
        else:
            a, h = g, e
        c = 2 * (w[..., i] + w[..., j]) / d
        rho = c * x[..., i] * x[..., j]
        slope = (dw[..., i] + dw[..., j]) / (w[..., i] + w[..., j]) - td
        ent = ent + rho * (h - a * slope)
        mu = (
            mu
            + (c * a)[..., None] * (x[..., j, None] * np.eye(3)[i] + x[..., i, None] * np.eye(3)[j])
            - (rho * a / d)[..., None] * w
        )
        if p is None:
            mu = mu + rho[..., None] * grad
    a, b, k = np.moveaxis(x, -1, 0)
    motif = (
        np.stack([b * k**3, a * k**3, 3 * a * b * k**2], axis=-1) - 4 * (a * b * k**3)[..., None]
    )
    mu = mu + (20 * R * FLINAK.motif[1] * np.asarray(t)[..., None]) * motif
    return ent, mu


def fusion(t):
    a = np.asarray(t)[..., None]
    return (
        [14518.0, 10847.0, 13763.0]
        + a * [128.435, 156.584, 127.035]
        + a * a * [0.008709, 0.00495, 0.007211]
        - a * np.log(a) * [21.494, 23.978, 20.962]
        - np.array([265000.0, 107000.0, 0.0]) / a
    )


def drives(x, t, params, model, prepared=None):
    a, b, c = np.moveaxis(
        (fusion(t) + value(x, t, params, model, prepared)[1]) / (R * np.asarray(t)[..., None]),
        -1,
        0,
    )
    with np.errstate(divide="ignore"):
        a, b, c = a + np.log(x[..., 0]), b + np.log(x[..., 1]), c + np.log(x[..., 2])
    return np.stack(
        [a, np.logaddexp(b, a - 18895 / (R * t)), np.logaddexp(c, b - 24770 / (R * t))], axis=-1
    )


def liquidus(x, params, model):
    prepared = anchor(x, params, model)

    def f(t):
        return drives(x, t, params, model, prepared).max(axis=-1)

    lo, hi = 700.0, 1360.0
    if np.any(f(lo) <= 0) or np.any(f(hi) >= 0):
        raise ArithmeticError("Outside liquidus bracket")
    for _ in range(35):
        mid = (lo + hi) / 2
        low = f(mid) > 0
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    return (lo + hi) / 2
