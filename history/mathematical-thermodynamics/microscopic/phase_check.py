"""Bounds on binary branch slopes and ternary phase driving forces."""

import numpy as np
from itertools import product
from base import R, TE, E, p, OUT, save
from contact import shape, calibrate, amplitude, NAMES, Kernel
from ternary import Mixture
from binary import liquidus, eutectic, drive
from scipy.constants import h, c, k


def run():
    data = np.genfromtxt(
        OUT / "stress.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    solved = data[data["roots"] == 1]
    rotors = np.genfromtxt(OUT / "rotors.csv", delimiter=",", names=True)
    assert min(rotors["H_TE"]) > -10500 and max(rotors["static"]) < 0
    assert min(rotors["xLi_eutectic"]) > 0.51 and max(rotors["xLi_eutectic"]) < 0.53
    assert min(rotors["Teut"]) > TE and min(rotors["min_cp"]) > 0
    # Conservative upper bound using x/(exp(x)-1) between 1-x/2 and 1.
    theta = h * c * 1.0e6 / k / np.array([19.0, 31.0, 17.75, 36.75])
    # |d[theta/(exp(theta/T)-1)]/dtheta| <= 1/2 for theta>=0
    maxvib = 0.5 * R * sum(abs(theta[:2] - theta[2:]))
    # Ordered g energies have nonnegative Cp by variance. Even granting the
    # maximum adverse vibration change cannot reverse the sign of H below.
    assert max(solved["H1360"]) + 2 * maxvib < 0.0
    assert min(solved["H_TE"]) - 2 * maxvib > -10200.0
    stars = solved[solved["name"] == "star8"]
    y_max = 0.5 + 0.45 * 4 / 3 + 0.05 * 2
    total = max(y_max * stars["induction"] + R * (stars["h"] + stars["J"] / 2)) + maxvib / 2
    assert total < 10500
    assert max(stars["induction"]) * (-1.5 * 2.05 / 3.55) < 0.0
    # Same sign argument for state-dependent oscillators via variance + local Cp.
    # Bound the negative Cp contribution more tightly by |Cp^E_v|<=R/2.
    assert max(stars["H1360"]) + (1360.0 - TE) * R / 2 < 0

    # H_fus is concave, minimum at one of the endpoints. Include solute partition.
    def hf(t):
        return (
            np.array([14518.0, 10847.0, 13763.0])
            - t * t * np.array([0.008709, 0.004950, 0.007211])
            + t * np.array([21.494, 23.978, 20.962])
            - 2 * np.array([265000.0, 107000.0, 0.0]) / t
        )

    lower = np.minimum(hf(TE), hf(1360.0))
    a = calibrate()
    vmin, vmax = solved["xLi_eutectic"].min(), solved["xLi_eutectic"].max()
    assert 0.51 < vmin < vmax < 0.53 and np.min(solved["Teut"]) > TE
    fLi = shape(a, 0.51)
    fK = shape(a, 0.53)
    partials = np.array([fLi[0] + 0.49 * fLi[1], fK[0] - 0.53 * fK[1]])
    margin = lower[[0, 2]] - 10500 * partials
    assert min(margin) > 0
    assert max(p.f.fusion(1360.0)) < 0
    eta = 2 * np.arctanh(a) / np.log(4.1 / 3.0)
    m = Mixture(amplitude("tree8"), eta)
    rows = []
    for label, x in [("nominal", E), ("ANL", p.ANL)] + [
        (r[0], np.array(r[1:4]) / 100) for r in p.f.ROWS[1:]
    ]:
        low = lower + np.min(
            [
                m.partials(x) @ np.array([n, l, -88.75])
                for n, l in product([-3200.0, 0.0], [-10500.0, 0.0])
            ],
            axis=0,
        )
        assert min(low) > 0.0
        rows.append([label, *x, *low])
    save("ternary_margins", "label Li Na K Li_lower Na_lower K_lower", rows)
    # Direct curve check on the six central functions and both branches
    curves = []
    for name in NAMES:
        f = Kernel(amplitude(name), a)
        x0, t0 = eutectic(f)
        xs = np.r_[np.linspace(0.005, x0, 101), np.linspace(x0, 0.995, 101)[1:]]
        ts = np.array([liquidus(f, x) for x in xs])
        assert np.all(np.diff(ts[:101]) < 0) and np.all(np.diff(ts[100:]) > 0)
        for x, t in zip(xs, ts):
            y = drive(f, x, t)
            assert abs(max(y)) < 1.0e-8
            curves.append([name, x, t, *y])
    save("phase_curves", "name xLi T Li K", curves)
    save(
        "phase_margins",
        "solutions max_vib max_local min_x max_x min_T max_T min_Li min_K",
        [
            [
                len(solved),
                maxvib,
                total,
                vmin,
                vmax,
                min(solved["Teut"]),
                max(solved["Teut"]),
                *margin,
            ]
        ],
    )
    print("phase checks", len(solved), maxvib, total, vmin, vmax, margin)


if __name__ == "__main__":
    run()
