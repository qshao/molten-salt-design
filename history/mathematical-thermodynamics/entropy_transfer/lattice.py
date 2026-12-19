"""Crystalline reaction energies for 1/2 LiF + 1/2 MF -> 1/2 LiMF2.
Archive-derived harmonic sensitivity. Imaginary modes receive a stated scenario.
"""

import numpy as np
from functools import lru_cache
from base28 import R, IN, save, read
from extract_spectra import THETA
from phase_reference import fusion, compound_d, compound_sp

EV_MOL = 96485.33212331002
BOHR = 0.529177210544
CRYS = read("crystals", IN)
TAGS = tuple(r["formula"] for r in CRYS)
IDS = tuple(int(r["id"]) for r in CRYS)
M = np.loadtxt(IN / "modes.csv", delimiter=",", skiprows=1)
EXP_CELL = {3: (5.83, 11.16, 7.86, 94 + 55 / 60), 4: (6.01, 11.64, 8.18, 90.75)}
EPS = np.array([float(a["eps"]) for a in CRYS[:5]])
BORN = np.array([float(a["z"]) for a in CRYS[:5]])
VOL = np.array([float(a["volume"]) / (int(a["atoms"]) / 2) for a in CRYS])
ELEC = VOL[:5] * 3 / (4 * np.pi) * (EPS - 1) / (EPS + 2)


def static():
    datasets = {}
    for r in read("static", IN):
        d = datasets.setdefault(r["source"], {})
        d[r["formula"]] = float(r["formation_eV_atom"])
        if r["energy_eV_atom"]:
            datasets.setdefault("raw25", {})[r["formula"]] = float(r["energy_eV_atom"])
    datasets["PS"] = {r["formula"]: float(r["E_eV"]) / int(r["atoms"]) for r in CRYS}
    return {
        (j, name): EV_MOL * (2 * e[TAGS[j + 2]] - e["LiF"] - e[TAGS[j]])
        for name, e in datasets.items()
        for j in (3, 4)
        if TAGS[j + 2] in e
    }


E = static()


@lru_cache(None)
def spectrum(i, mesh=24, nac=0, imag="abs"):
    z = M[(M[:, 0] == IDS[i]) & (M[:, 1] == mesh) & (M[:, 2] == (nac if i < 5 else 0))]
    w, f = z[:, 3:].T
    assert w.sum() == mesh**3 * int(CRYS[i]["primitive"]) * 3
    w = w * (6 / w.sum())
    if imag == "abs":
        f = abs(f)
    elif imag == "omit":
        w = w * (f > 0)
        f = abs(f)
    else:
        f = np.where(f < 0, float(imag), f)
    assert f.min() > 0
    return f * THETA, w


def oscillators(t, z, w, chunk=128):
    t = np.asarray(t, float)
    assert np.min(t) >= 0

    def one(q):
        v = np.where(q > 0, q, 1)[..., None]
        y = z / v
        m = -np.expm1(-y)
        f = R * np.sum((z / 2 + v * np.log(m)) * w, axis=-1)
        h = R * np.sum(z * (0.5 + np.exp(-y) / m) * w, axis=-1)
        c = R * np.sum(y**2 * np.exp(-y) / m**2 * w, axis=-1)
        return np.where(
            q > 0, np.stack([f, h, c]), np.array([R * (w @ z) / 2] * 2 + [0])[:, None]
        )

    return np.concatenate(
        [one(t.ravel()[i : i + chunk]) for i in range(0, t.size, chunk)], axis=1
    ).reshape((3,) + t.shape)


def state(i, t, mesh=24, nac=0, imag="abs"):
    return oscillators(t, *spectrum(i, mesh, nac, imag))


def vibration(j, t, mesh=24, nac=0, imag="abs"):
    def a(i):
        return state(i, t, mesh, nac, imag)

    return a(j + 2) - 0.5 * (a(0) + a(j))


def reaction(j, t, source="PS", mesh=24, nac=0, imag="abs"):
    a = vibration(j, t, mesh, nac, imag)
    a[:2] += E[j, source]
    return a


def old(j, t, ref="SP"):
    c = compound_sp(j, t) if ref == "SP" else compound_d(t)
    return (fusion(0, t, ref) + fusion(j, t, ref)) / 2 - c


def main():
    save(
        "energies",
        "j method eV_atom J_mol_salt",
        [[j, k, v / EV_MOL / 2, v] for (j, k), v in E.items()],
    )
    save(
        "dielectric",
        "species volume epsilon Born alpha_A3 alpha_au",
        [
            [TAGS[i], VOL[i], EPS[i], BORN[i], ELEC[i], ELEC[i] / BOHR**3]
            for i in range(5)
        ],
    )
    lattice = []
    for j in (3, 4):
        x = CRYS[j + 2]
        a, b, c, beta = EXP_CELL[j]
        vol = a * b * c * np.sin(np.radians(beta)) / 16
        lattice.append(
            [
                j,
                vol,
                VOL[j + 2],
                VOL[j + 2] / vol - 1,
                float(x["beta"]) - beta,
                VOL[j + 2] - (VOL[0] + VOL[j]) / 2,
            ]
        )
    save("volumes", "j exp PS drel dbeta reaction_volume", lattice)
    tt = np.array(
        [
            0.0,
            298.15,
            500.0,
            600.0,
            650.0,
            700.0,
            732.9,
            743.15,
            748.15,
            750.0,
            752.0,
            760.0,
            767.15,
            770.0,
            800.0,
            900.0,
            1000.0,
        ]
    )
    rows = []
    for j in (3, 4):
        for mesh, nac, p in [
            (12, 0, "abs"),
            (24, 0, "abs"),
            (24, 1, "abs"),
            (24, 0, "omit"),
            (24, 0, "0.01"),
            (24, 0, "0.5"),
        ]:
            v = vibration(j, tt, mesh, nac, p)
            for t, (f, h, c) in zip(tt, v.T, strict=True):
                rows.append([j, mesh, nac, p, t, f, h, c, (h - f) / t if t else 0])
    save("vibrations", "j mesh nac imag T F U Cv S", rows)
    rows = []
    for j in (3, 4):
        for name, a in [(k, reaction(j, tt[1:], k)) for m, k in E if j == m] + [
            (r, old(j, tt[1:], r)) for r in (["SP", "D"] if j == 4 else ["SP"])
        ]:
            for t, (f, h, c) in zip(tt[1:], a.T, strict=True):
                rows.append([j, name, t, f, h, c, (h - f) / t])
    save("formation", "j method T G H C S", rows)
    save(
        "lattice_thermal",
        "species T F U Cv S",
        [
            [TAGS[i], t, f, h, c, (h - f) / t]
            for i in range(len(CRYS))
            for t, (f, h, c) in zip(tt[1:], state(i, tt[1:]).T, strict=True)
        ],
    )


if __name__ == "__main__":
    main()
