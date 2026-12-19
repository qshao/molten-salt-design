"""Continuous hot-input sensitivity of the four-temperature contrast."""

import numpy as np
from fractions import Fraction
from base import R, TB, H0, GB, HOT, D1, D2, save, read, vib
from rotor_bound import states
from scipy.special import xlogy
from network import spin

TEMP = np.array([800.0, 950.0, 1150.0, 1300.0])
NUM = np.array([32, -95, 115, -52])
W = NUM / 294.0


def values(h, j, t, case):
    if case == "rotor":
        return states(h, j, t)
    l = np.zeros((len(h), len(t)))
    r = l + 1
    h = h[:, None]
    j = j[:, None]
    for _ in range(45):
        m = (l + r) / 2
        test = m < np.tanh((h + j * m) / t)
        l = np.where(test, m, l)
        r = np.where(test, r, m)
    hh = -R * m * (h + 0.5 * j * m)
    if t[0] == TB:
        v = m[:, 0]
        hh[:, 0] += R * TB * (xlogy(1 + v, 1 + v) + xlogy(1 - v, 1 - v)) / 2
    return hh


def bracket(cells, t, case):
    left = values(*cells[:, :2].T, t, case)
    right = values(*cells[:, 2:].T, t, case)
    assert np.min(left - right) > -2.0e-6
    if case == "mean":
        ref = np.array([vib(z, "V51", 2)[int(z != TB)] for z in t])
        left += ref
        right += ref
    return right - 2.0e-6, left + 2.0e-6


def screen(case):
    cells = np.array([[0.001, 0.0, 6000.0, 6000.0]])
    rows = []
    target = 43.0 if case == "rotor" else 62.0
    for step in range(22):
        lo, hi = bracket(cells, np.array([TB, 1176.0, 1360.0]), case)
        y = np.array([H0, H0 + 184 * HOT]) - GB
        scale = np.array([D1, D2])
        keep = np.all(
            (hi[:, 1:] - lo[:, 0, None] >= y - scale) & (lo[:, 1:] - hi[:, 0, None] <= y + scale),
            axis=1,
        )
        cells = cells[keep]
        if step >= 6:
            a, b = bracket(cells, TEMP, case)
            low = np.minimum(a * W, b * W).sum(axis=1)
            high = np.maximum(a * W, b * W).sum(axis=1)
            keep = high >= target if case == "rotor" else low <= target
            rows.append([case, step, len(cells), sum(keep), min(low), max(high), target])
            cells = cells[keep]
            if not len(cells):
                break
        mid = (cells[:, :2] + cells[:, 2:]) / 2
        delta = mid - cells[:, :2]
        v = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
        a = (cells[None, :, :2] + v[:, None, :] * delta).reshape(-1, 2)
        cells = np.c_[a, a + np.tile(delta, (4, 1))]
        if len(cells) > 300000:
            break
    return rows


def run():
    assert (
        sum(NUM) == 0
        and TEMP @ NUM == 0
        and sum(Fraction(int(v), int(t)) for v, t in zip(NUM, TEMP)) == 0
    )
    assert sum(abs(NUM)) == 294
    rows = []
    for case in ["rotor", "mean"]:
        v = screen(case)
        print(v[-1], flush=True)
        rows.extend(v)
    save("four_bound", "model depth n unresolved low high target", rows)
    data = []
    for f in ("rotors", "stress"):
        for r in read(f):
            if r.get("roots", "1") != "1" or r.get("count", "1") != "1":
                continue
            name = r.get("name", "rotor" if r.get("z") == "0" else "rotor8")
            if name in ("star8", "inverse"):
                continue
            h, j = map(float, [r["h"], r["J"]])
            if f == "rotors":
                from orient import state

                def enthalpy(t):
                    return state(int(r["z"]), h, j, t, full=False)[1]
            else:
                from contact import CONSTANTS

                z, s, n = CONSTANTS[name]

                def enthalpy(t):
                    return spin(z, h, j, t)[1] + vib(t, s, n)[1]

            val = W @ np.array([enthalpy(t) for t in TEMP])
            data.append([name, r["i"], r["j"], val])
    save("four_values", "model i j value", data)
    for name in sorted(set(a[0] for a in data)):
        v = [r[3] for r in data if r[0] == name]
        s = [r[3] for r in data if r[0] == name and r[1] == r[2] == "10"]
        print(name, min(v), s[0], max(v))


if __name__ == "__main__":
    run()
