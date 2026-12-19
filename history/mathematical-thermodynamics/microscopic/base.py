"""Inputs and comparison conventions inherited from the previous binary studies."""

from pathlib import Path
import csv
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE.parent / "ordering"))
from joint_test import (
    Joint as Joint,
    p as p,
    E as E,
    R as R,
    TE as TE,
    phase as phase,
    mixing as mixing,
)
from coordination import (
    TB as TB,
    SREF as SREF,
    setup as setup,
    band as band,
    BASE as BASE,
    A as A,
    CP as CP,
    SE as SE,
    COLD as COLD,
    DS as DS,
)
from matched import T as T, H as H
from vibration import PEAKS, LI, KF, modes
from scipy.constants import (
    physical_constants as constants,
    Avogadro as NA,
    elementary_charge,
    epsilon_0,
)


def save(name, fields, rows):
    with (OUT / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields.split())
        for r in rows:
            assert len(r) == len(fields.split()), (name, r, fields)
            w.writerow(r)


def read(name):
    with (OUT / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


obs = np.genfromtxt(HERE.parent / "ordering" / "matched_hot.csv", names=True, delimiter=",")
L1, L2 = obs["H_linear"]
D1, D2 = obs["independent_scale"]
HOT = (L2 - L1) / 184
HS = np.hypot(D1, D2) / 184
H0 = -18670.5 / 4
GB = H0 - TB * SREF
PHASE = phase(2)
REF = 18051.0


def vib(t, case="V51", n=2):
    if n == 0 or case == "none":
        return np.zeros(3)
    return modes([*PEAKS[case], LI[0], KF[0]], t, n)


def contrast(enthalpy):
    def sec(a):
        return (enthalpy(a + 50) - enthalpy(a)) / 50

    d = (1 / (1000 * 1050) - 1 / (1250 * 1300)) / (1 / (800 * 850) - 1 / (1250 * 1300))
    return sec(1000) - d * sec(800) - (1 - d) * sec(1250)


def scale(alpha, r1, r2):
    # Polarizability in Bohr^3. Distances in angstroms. Molar induction energy.
    coul = NA * elementary_charge**2 / (4 * np.pi * epsilon_0 * 1.0e-10)
    alpha_A3 = alpha * (constants["Bohr radius"][0] * 1.0e10) ** 3
    return 0.5 * coul * alpha_A3 * (1 / r1**2 - 1 / r2**2) ** 2
