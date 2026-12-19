"""Test thermal mechanisms at fixed primary panel and separate secondary tests."""

import numpy as np
from base27 import PARENT, PARAMS, R, CENTER, CENTRAL, save
from reevaluate import errors, HEAD, summarize
from environment import ANCHOR_ADD
from population import PURE_CP
from phase import ASSAY, NOMINAL, MASS, edge, read
from evaluate import value, fusion
from model import state
from thermal_motif import term, weight, LAWS
from tail import full
from cages import Gate, result, corrected
from semigrand import signed, same_T, select, energy_chords

DB = read(
    "database_comparison", "case", "pair", "group pctLi pctNa pctK calculation_K"
).T
CALVET = np.genfromtxt(PARENT / "inputs/calvet24.csv", delimiter=",", skip_header=1)
MASS_N = NOMINAL @ MASS
SNAP = tuple(p[:, 0] for p in PARAMS)


def fields(x, t, kind, par=SNAP, model=ANCHOR_ADD):
    h, mu = (
        result(x, t, model, par) if isinstance(model, Gate) else value(x, t, par, model)
    )
    _, dm, dh, _ = term(x, t, kind, par)
    return h + dh, mu + dm


def drives(x, t, kind, par=SNAP, model=ANCHOR_ADD):
    _, mu = fields(x, t, kind, par, model)
    with np.errstate(divide="ignore"):
        a, b, c = np.moveaxis(
            np.log(x) + (fusion(t) + mu) / np.asarray(R * t)[..., None], -1, 0
        )
    return np.stack(
        [a, np.logaddexp(b, a - 18895 / (R * t)), np.logaddexp(c, b - 24770 / (R * t))],
        axis=-1,
    )


def line(x, kind, par=SNAP, model=ANCHOR_ADD):
    def fn(t):
        return np.max(drives(x, t, kind, par, model), axis=-1)

    lo, hi = 695.0, 1360.0
    assert np.all(fn(lo) > 0) and np.all(fn(hi) < 0)
    for _ in range(38):
        mid = (lo + hi) / 2.0
        up = fn(mid) > 0
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    return (lo + hi) / 2.0


def invariant(kind, par=SNAP, model=ANCHOR_ADD):
    def unpack(a):
        return np.column_stack([a[:, :2], 1 - a[:, :2].sum(axis=1)]), a[:, 2]

    def residual(a):
        x, t = unpack(a)
        return drives(x, t, kind, par, model)

    a = np.tile([0.465, 0.115, 733.0], (np.size(par[0]), 1))
    eps = np.array([1.0e-6, 1.0e-6, 1.0e-3])
    for _ in range(9):
        f = residual(a)
        if np.max(abs(f)) < 1e-11:
            break
        jac = np.stack(
            [(residual(a + h) - f) / d for h, d in zip(np.diag(eps), eps)], axis=-1
        )
        a -= np.linalg.solve(jac, f[..., None])[..., 0]
    assert np.max(abs(residual(a))) < 1e-9
    x, t = unpack(a)
    u = np.exp(-18895 / (R * t))
    v = (1 - u) * np.exp(-24770 / (R * t))
    k = x[:, 2] / (1 - v)
    n = (x[:, 1] - k * v) / (1 - u)
    assert min(k.min(), n.min(), (1 - k - n).min()) > 0.0
    temp = t[:, None]
    hf = (
        [14518.0, 10847.0, 13763.0]
        - temp**2 * [0.008709, 0.004950, 0.007211]
        + temp * [21.494, 23.978, 20.962]
        - 2 * np.array([265000.0, 107000.0, 0]) / temp
    )
    h = fields(x, t, kind, par, model)[0]
    return x, t, (x * hf).sum(axis=1) + h - k * v * 24770 - n * u * 18895


def binary_panel(m=ANCHOR_ADD):
    _, g = errors(m)
    extra = []
    for a, lo, hi, y, b in [
        (0.75, 1158.0, 1344.0, 69.1, 4.6),
        (0.5, 884.0, 1083.0, 77.1, 5.8),
        (0.25, 1157.0, 1330.0, 75.0, 5.5),
    ]:
        x = edge(a, (0, 2))
        cp = (value(x, hi, PARAMS, m)[0] - value(x, lo, PARAMS, m)[0]) / (hi - lo)
        extra.append((cp + x @ PURE_CP - y) / b)
    return dict(**g, Cp_beil=np.column_stack(extra))


def combined(g, t, h):
    return full(
        dict(
            **g,
            assay=((t - 749.05) / 2.1)[:, None],
            fusion=((h - 18180) / 630.0)[:, None],
        )
    )


def heat(kind, model=ANCHOR_ADD):
    def ent(t):
        return fields(NOMINAL, t, kind, CENTRAL, model)[0]

    a, d, y = CALVET.T
    calvet = ((ent(a + d) - ent(a)) / d + NOMINAL @ PURE_CP) / MASS_N
    t = np.arange(500, 701, 50) + 273.15
    anl = (
        np.array(
            [
                (
                    corrected(NOMINAL, b, model)[1]
                    if isinstance(model, Gate)
                    else state(NOMINAL, b, model).cp
                )
                for b in t
            ]
        )
        + term(NOMINAL, t, kind)[3]
        + NOMINAL @ PURE_CP
    ) / MASS_N
    return calvet, y, anl, np.array([1.63, 1.64, 1.65, 1.64, 1.66])


def main():
    panel = []
    lo = []
    hi = []
    eut = []
    raw = []
    path = []
    g = binary_panel()
    for kind in LAWS:
        x, t, h = invariant(kind)
        ass = line(ASSAY, kind)
        scores = combined(g, ass, h)
        panel.append([kind, *summarize(scores)])
        batch = line(DB[:, 1:4] / 100.0, kind, CENTRAL)
        no = line(NOMINAL, kind, CENTRAL)
        u, v, w, y = heat(kind)
        lo.append(
            [
                kind,
                *x[CENTER],
                t[CENTER],
                h[CENTER],
                ass[CENTER],
                no,
                *signed(batch - DB[:, -1]),
                *signed(u - v),
                *signed(w - y),
            ]
        )
        eut.append(
            [
                kind,
                t.min(),
                t.max(),
                h.min(),
                h.max(),
                ass.min(),
                ass.max(),
                sum(abs(h - 18180.0) <= 630),
                sum(abs(ass - 749.05) <= 2.1),
            ]
        )
        for a, b, c in zip(DB[:, 0], batch, DB[:, -1]):
            raw.append([kind, "database", a, b, c, b - c])
        for a, b, c in zip(CALVET[:, 0], u, v):
            raw.append([kind, "Calvet", a, b, c, b - c])
        for a, b, c in zip(np.arange(500, 701, 50) + 273.15, w, y):
            raw.append([kind, "ANL", a, b, c, b - c])
        for f in np.linspace(733, 1360, 210):
            _, _, q, r = term(NOMINAL, f, kind)
            cp = state(NOMINAL, f, ANCHOR_ADD).cp + NOMINAL @ PURE_CP + r
            path.append([kind, f, weight(f, kind)[0], q, r, cp])
        for f in range(800, 1301, 100):
            for subset, cut, stable in [
                ("all", 0.02, False),
                ("stable", 0.02, True),
                ("broad", 0.01, False),
                ("core", 0.05, False),
            ]:
                z, comp = select(f, cut, stable)
                if len(z) < 2:
                    continue
                d = same_T(z, comp, f, kind)
                far = d["far"]
                if not far.any():
                    continue
                diff = (d["diff"][far] - d["bet"][far]) / d["norm"][far]
                chord = energy_chords(z, comp, d)
                if chord is not None:
                    _, use, h0, h, c0, c, _ = chord
                    costs = [
                        sum(use),
                        *signed((h - h0)[use])[1::2],
                        *signed((c - c0)[use])[1::2],
                    ]
                else:
                    costs = [0, "", "", "", ""]
                hi.append(
                    [
                        kind,
                        f,
                        subset,
                        len(z),
                        far.sum(),
                        *signed(diff),
                        *signed(d["pair"])[1::2],
                        *signed(d["xx"] - d["ref"])[1::2],
                        *costs,
                    ]
                )
    save("motif_panel", "law " + HEAD, panel)
    save(
        "motif_phases",
        "law Li Na K T H assay nominal db_bias db_rms db_med db_max cal_bias cal_rms cal_med cal_max anl_bias anl_rms anl_med anl_max",
        lo,
    )
    save(
        "motif_grid",
        "law T_lo T_hi H_lo H_hi assay_lo assay_hi within_H within_assay",
        eut,
    )
    save("motif_tests", "law series code prediction target residual", raw)
    save(
        "motif_external",
        "law T subset n pairs bias rms med max mu_rms mu_max xx_rms xx_max chords h_rms h_max c_rms c_max",
        hi,
    )
    save("motif_thermal", "law T weight H Cp Cp_total", path)


if __name__ == "__main__":
    main()
