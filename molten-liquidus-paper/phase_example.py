"""Check the NaF saturation example and draw the liquidus and driving forces."""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from figures import plt, setup, save, ink, green, red, violet
from equilibria import sp
from dft_liquidus import R, excess, liquidus, c

root = Path(__file__).resolve().parent
data = root / "results"
from paper_data import measurements

obs = measurements().query("system=='NC-F'").set_index("id")
z = float(obs.at["55", "x"])
T0 = 1130.0
Tobs = float(obs.at["55", "observed"])


def reference(x):
    return sp("NC-F", x)


def drive(x, T, modified):
    na = 10847 + T * (156.584 + 0.00495 * T - 23.978 * np.log(T)) - 107000 / T
    cs = 3451 + T * (176.219 + 0.008872 * T - 27.372 * np.log(T))
    if modified:
        f, d = excess(x, T)
        a, b = R * T * (f + (1 - x) * d), R * T * (f - x * d)
    else:
        a = (1 - x) ** 2 * (955 + 5436 * x)
        b = x * x * (955 + 2718 * (2 * x - 1))
    return na + R * T * np.log(x) + a, cs + R * T * np.log1p(-x) + b


examples = []
for name, fn, modified in [("SP", reference, False), ("DFT-informed", liquidus, True)]:
    for T in [1125.0, T0, 1135.0, 1140.0]:
        sat = brentq(lambda x: fn(x) - T, 0.4, 0.8)
        Na, Cs = drive(z, T, modified)
        assert Cs < 0 and (Na > 0) == (z > sat)
        assert abs(drive(sat, T, modified)[0]) < 1e-6
        assert drive(sat, T, modified)[1] < 0
        frac = max(0.0, (z - sat) / (1 - sat))
        xl = min(z, sat)
        assert abs(frac + (1 - frac) * xl - z) < 1.0e-11
        examples.append(
            dict(
                model=name,
                T_K=T,
                z_NaF=z,
                T_liquidus_K=fn(z),
                saturation_x=sat,
                liquid_x=xl,
                solid_mol_fraction=frac,
                NaF_drive_at_z_Jmol=Na,
                CsF_drive_at_z_Jmol=Cs,
            )
        )
case = pd.DataFrame(examples)
case.to_csv(data / "phase_example.csv", index=False)
selected = case[case.T_K.eq(T0)]
print(selected.to_string(index=False))
assert np.allclose(selected.saturation_x, [0.64690, 0.57616], atol=5e-6, rtol=0)
assert np.allclose(selected.solid_mol_fraction, [0, 0.027786], atol=5e-7, rtol=0)
assert np.allclose(selected.NaF_drive_at_z_Jmol, [-750.6, 152.6], atol=0.05, rtol=0)
assert np.allclose(selected.T_liquidus_K, [1104.08, 1135.39], atol=0.005, rtol=0)
q = (drive(z, T0, True)[0] - drive(z, T0, False)[0]) / (R * T0)
assert round(100 * np.expm1(q), 2) == 10.09 and round(-R * q, 3) == -0.799
assert abs(-drive(z, Tobs, False)[0] / Tobs - 0.944) < 0.0005
# Fixed point, composition stress for the original DSC symbol.
assert liquidus(z - 0.005) > T0 and reference(z + 0.005) < T0
assert np.isclose(liquidus(c), 882.9054812250872)
fig, (a, b) = plt.subplots(1, 2, figsize=(7.45, 3.8))
setup(a, "A   NaF liquidus", "Mole fraction of NaF", "Temperature (K)")
setup(
    b,
    "B   At 58.79 mol% NaF",
    "Temperature (K)",
    r"$D_{\mathrm{NaF}}$ (kJ/mol)",
)
x = np.linspace(0.43, 0.72, 116)
ts = np.linspace(1085, 1160, 141)
for fn, mod, col, ls, lab in [
    (liquidus, True, green, "-", "DFT-SEAM (ours)"),
    (reference, False, ink, "--", "Sangster–Pelton"),
]:
    a.plot(x, [fn(p) for p in x], ls, c=col, label=lab)
    b.plot(ts, drive(z, ts, mod)[0] / 1000, ls, c=col)
    b.scatter(fn(z), 0, marker="o", color=col, s=24, zorder=4)
    b.scatter(T0, drive(z, T0, mod)[0] / 1000, marker="o", color=col, s=25, zorder=4)
for study, marker, col, lab in [
    ("Lipkina", "o", red, "Lipkina et al."),
]:
    rows = obs[obs.study.eq(study)]
    a.scatter(
        rows.x,
        rows.observed,
        marker=marker,
        s=35,
        edgecolor=col,
        lw=1.3,
        facecolor="white",
        zorder=5,
        label=lab,
    )
a.axhline(T0, ls=":", c="#495560", lw=1.15)
a.axvline(z, ls=":", c="#495560", lw=1.15)
a.plot(
    z,
    T0,
    marker="x",
    ls="none",
    c="k",
    ms=6,
    mew=1.35,
    zorder=6,
    label="Bath at 1130 K",
)
a.set(
    xlim=(0.43, 0.72),
    ylim=(1000, 1210),
    xticks=[0.45, 0.50, 0.55, 0.60, 0.65, 0.70],
    yticks=[1000, 1050, 1100, 1150, 1200],
)
b.axvline(T0, ls=":", c="#495560", lw=1.15)
b.axhline(0, c="#495560", lw=0.9)
b.set(
    xlim=(1085, 1160),
    ylim=(-1.85, 1.65),
    xticks=[1090, 1110, 1130, 1150],
    yticks=[-1.5, -1, -0.5, 0, 0.5, 1, 1.5],
)
fig.legend(
    handles=a.get_legend_handles_labels()[0],
    loc="lower center",
    ncol=2,
    fontsize=9.6,
    frameon=False,
)
fig.subplots_adjust(bottom=0.335, wspace=0.36)
save(fig, "figure3")
