"""Continuous parameter screen for the three-dimensional longitudinal mean field."""

from base import R, TB, TE, H0, GB, HOT, D1, D2, save, COLD, DS
from fusion_bound import base as geometry, MEAS, ERR
from contact import calibrate, amplitude
from orient import model, fit
import numpy as np

U = np.array([TB, 1176.0, 1360.0, 800.0, 850.0, 1000.0, 1050.0, 1250.0, 1300.0, 884.0, 1083.0, TE])
theta = (1 / (1000 * 1050) - 1 / (1250 * 1300)) / (1 / (800 * 850) - 1 / (1250 * 1300))
coeff = np.array([theta, -theta, -1.0, 1.0, 1 - theta, theta - 1]) / 50


def response(x):
    z = np.maximum(x, 1.0e-3)
    return np.where(x < 1.0e-3, x * (1 / 3 - x * x / 45), 1 / np.tanh(z) - 1 / z)


def states(h, j, t):
    h = h[:, None]
    j = j[:, None]
    lo = np.zeros((len(h), len(t)))
    hi = lo + 1
    for _ in range(44):
        m = 0.5 * (lo + hi)
        sign = m < response((h + j * m) / t)
        lo = np.where(sign, m, lo)
        hi = np.where(sign, hi, m)
    m = 0.5 * (lo + hi)
    v = (h + j * m) / t
    h0 = -R * m * (h + 0.5 * j * m)
    if t[0] == TB:
        h0[:, 0] = R * (j[:, 0] * m[:, 0] ** 2 / 2 - TB * np.log(np.sinh(v[:, 0]) / v[:, 0]))
    return h0


def bound(cells, t):
    lower = states(*cells[:, 2:].T, t)
    upper = states(*cells[:, :2].T, t)
    assert np.min(upper - lower) > -2.0e-6
    return lower - 2.0e-6, upper + 2.0e-6


def screen(full):
    # h,J in kelvin, finite search range. Use enthalpy and G monotonicity.
    cells = np.array([[0.001, 0.0, 6000.0, 6000.0]])
    out = []
    eta = 2 * np.arctanh(calibrate()) / np.log(4.1 / 3)
    w, h = geometry(eta)
    centers = np.array([H0, H0 + 184 * HOT])
    scales = np.array([D1, D2])
    old = 0.0
    for step in range(21):
        l, u = bound(cells, U[:3])
        low = GB + l[:, 1:] - u[:, 0, None]
        high = GB + u[:, 1:] - l[:, 0, None]
        keep = np.all((high >= centers - scales) & (low <= centers + scales), axis=1)
        cells, l, u = cells[keep], l[keep], u[keep]
        if step >= 6:
            if full:
                x, y = bound(cells, U[9:])
                low = (x[:, 1] - y[:, 0]) / 199
                high = (y[:, 1] - x[:, 0]) / 199
                lower_f = h + w * (GB + x[:, 2] - u[:, 0])
                upper_f = h + w * (GB + y[:, 2] - l[:, 0])
                keep = (
                    (high >= COLD - DS)
                    & (low <= COLD + DS)
                    & (lower_f <= MEAS + ERR)
                    & (upper_f >= MEAS - ERR)
                )
                cells = cells[keep]
            a, b = bound(cells, U[3:9])
            upper = np.maximum(a * coeff, b * coeff).sum(axis=1)
            goal = 1.8 if not full else 1.55
            unresolved = upper >= goal
            old = max(old, upper.max())
            out.append([int(full), step, len(cells), sum(unresolved), upper.max(), goal])
            cells = cells[unresolved]
            if len(cells) == 0:
                break
        (cells[:, :2] + cells[:, 2:]) / 2
        sizes = (cells[:, 2:] - cells[:, :2]) / 2
        vs = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
        low = (cells[None, :, :2] + vs[:, None, :] * sizes).reshape(-1, 2)
        cells = np.c_[low, low + np.tile(sizes, (4, 1))]
        if len(cells) > 220000:
            break
    return out


def run():
    rows = []
    for full in (False, True):
        vals = screen(full)
        print(vals[-4:])
        rows.extend(vals)
    save("screen", "require_cp_fusion depth kept unresolved largest_remaining target", rows)
    data = []
    for name in ["inverse", "tree8", "mean", "rotor", "rotor8", "star8"]:
        f = (
            amplitude(name)
            if not name.startswith("rotor")
            else model(0 if name == "rotor" else 8, *fit(0 if name == "rotor" else 8)[0])[0]
        )
        for t in [
            TE,
            765.0,
            800.0,
            825.0,
            850.0,
            884.0,
            900.0,
            950.0,
            975.0,
            1000.0,
            1025.0,
            1050.0,
            1083.0,
            1121.0,
            1176.0,
            1250.0,
            1275.0,
            1300.0,
            1360.0,
        ]:
            g, h, c = f(t)
            data.append([name, t, g, h, c, (h - g) / t, t * t * c])
    save("curves", "model T g h cp s scaled", data)


if __name__ == "__main__":
    run()
