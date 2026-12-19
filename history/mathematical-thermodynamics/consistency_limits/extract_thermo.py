"""Recover reference-independent diagnostics from public semigrand moments.

Run python extract_thermo.py /path/to/lif-naf-kf to check the archived csv.
The raw upstream repository is not required to run the study.
"""

from pathlib import Path
import sys
import csv
import hashlib
import numpy as np
from scipy.constants import Avogadro, electron_volt
from base27 import INPUTS, R

VERSION = "90de13e0edaa5e6d4afebceec537c81e3578f0f7"
ROOT = "simulation_data/thermodynamics/lif-naf-kf/mupt/"
URL = f"https://gitlab.com/bortokdanil/lif-naf-kf/-/raw/{VERSION}/"
FILES = [
    "liquid_1200_k/liquid_1200.txt",
    "liquid_high_temperature_01/liquid_high_temperature_01.txt",
    "liquid_high_temperature_02/liquid_high_temperature_02.txt",
    "liquid_series/liquid_series_1.txt",
    "liquid_temperature_series/liquid_series_1.txt",
    "liquid_temperature_series/liquid_series_2.txt",
    "liquid_temperature_series/liquid_series_3.txt",
    "liquid_temperature_series/liquid_series_3_0.txt",
    "liquid_temperature_series/liquid_series_4.txt",
    "liquid_temperature_series/liquid_series_5.txt",
    "liquid_temperature_series/liquid_series_6.txt",
]
F = Avogadro * electron_volt
COLUMNS = "file id K steps N x y muLi muNa E Cee Cex Cey Cxx Cxy Cyy Xi_xx Xi_xy Xi_yy Ex Ey Cproj".split()


def convert(i, r):
    assert len(r) in (30, 40)
    short = len(r) == 30
    s = 7 if short else 4
    # q1,q2 (Li,Na) are atom fractions. Multiply composition and energy by two.
    t, n = r[1], int(r[-2] / 2)
    assert n == 256
    e, x, y = 2 * r[[s, s + 4, s + 8]]
    if short:
        assert tuple(r[4:7]) == (0.0, 0.0, 1.0)
        iec, im, imxy, ixy = 19, 23, 25, 26
    else:
        assert np.isclose(1 - x - y, 2 * r[16])
        iec, im, imxy, ixy = 20, 26, 29, 32
    # C is covariance of the estimated (E,x,y) means, in eV/formula unit.
    C = np.diag((2 * r[[s + 1, s + 5, s + 9]]) ** 2)
    C[0, 1] = C[1, 0] = 4 * r[im]
    C[0, 2] = C[2, 0] = 4 * r[im + 1]
    C[1, 2] = C[2, 1] = 4 * r[imxy]
    assert np.linalg.eigvalsh(C)[0] >= -1e-14
    # Keep the raw fluctuations distinct from C.
    comp = np.array([x, y])
    q = 4 * r[[s + 6, ixy, ixy, s + 10]].reshape(2, 2) - np.outer(comp, comp)
    ec = 4 * r[[iec, iec + 2]] - e * comp
    v = 4 * r[s + 2] - e**2
    assert np.linalg.eigvalsh(q)[0] >= -1.0e-12
    if np.linalg.eigvalsh(q)[0] > 1.0e-9:
        slope = np.linalg.solve(q, ec)
        cp = (v - ec @ slope) * n * F * F / (R * t * t)
        assert cp > 0
    else:
        slope = np.full(2, np.nan)
        cp = np.nan
    return [
        i,
        int(r[0]),
        int(t),
        int(r[-1]),
        n,
        x,
        y,
        *r[2:4] * F,
        e * F,
        *C[np.triu_indices(3)] * [F**2, F, F, 1, 1, 1],
        *(n * q)[np.triu_indices(2)],
        *slope * F,
        cp,
    ]


def extract(paths):
    rows = []
    audit = []
    seen = {}
    copies = {}
    for i, (path, key) in enumerate(zip(paths, FILES, strict=True)):
        raw = np.loadtxt(path)
        count = dups = overlap = 0
        assert len(set(raw[:, 0])) == len(raw)
        for r in raw:
            row = convert(i, r)
            k = tuple(r[1:4])
            if k in seen:
                if np.allclose(
                    seen[k][5:], row[5:], equal_nan=True, rtol=1e-10, atol=1e-8
                ):
                    dups += 1
                else:
                    overlap += 1
                copies[i, row[1]] = seen[k][:2]
                continue
            count += 1
            seen[k] = row
            if 800 <= row[2] <= 1300:
                rows.append(row)
        audit.append(
            [
                i,
                key,
                hashlib.sha256(path.read_bytes()).hexdigest(),
                len(raw),
                count,
                dups,
                overlap,
            ]
        )
    return rows, audit, copies


def write(paths):
    rows, audit, copies = extract(paths)
    for name, cols, tab in [
        ("responses", COLUMNS, rows),
        ("catalog", "file path SHA256 rows unique repeated overlapping".split(), audit),
        (
            "duplicates",
            "omitted_file omitted_id included_file included_id".split(),
            [[*x, *y] for x, y in copies.items()],
        ),
    ]:
        with (INPUTS / (name + ".csv")).open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(cols)
            w.writerows(tab)


def verify(root):
    rows, audit, copies = extract([Path(root) / ROOT / k for k in FILES])
    with (INPUTS / "catalog.csv").open() as f:
        assert list(csv.reader(f))[1:] == [list(map(str, q)) for q in audit]
    with (INPUTS / "duplicates.csv").open() as f:
        assert list(csv.reader(f))[1:] == [
            list(map(str, (*x, *y))) for x, y in copies.items()
        ]
    archived = np.loadtxt(INPUTS / "responses.csv", skiprows=1, delimiter=",")
    np.testing.assert_allclose(archived, rows, rtol=2e-8, atol=1.0e-7, equal_nan=True)


if __name__ == "__main__":
    verify(sys.argv[1])
