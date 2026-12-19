"""Read-only access to the liquid reference and published readings."""

import csv
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
INPUTS = HERE / "inputs"
PARENT = HERE.parent / "coordination_response"
sys.path.insert(0, str(PARENT))
from probe import (  # noqa: E402
    observations,
    scenarios as scenarios,
    R as R,
    LI_K as LI_K,
    FLINAK as FLINAK,
)  # noqa: E402
from sharing import CENTRAL as CENTRAL  # noqa: E402

TEMPS = (1121, 1176, 1360)
LK = (0, 2)
NAMES = tuple(f"H{v}" for v in TEMPS)
GROUPS = (*NAMES, "Cp_beil", "assay", "fusion")
IDS, PARAMS = scenarios()
CENTER = IDS.index(("10", "10"))
assert CENTER == 220


def save(name, fields, rows):
    OUT.mkdir(exist_ok=True)
    columns = fields.split() if isinstance(fields, str) else fields
    with (OUT / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns)
        for row in rows:
            if len(row) != len(columns):
                raise ValueError((columns, row))
            w.writerow(row)


def read(name, folder=OUT):
    with (folder / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def vector():
    # In the XObject, larger first coordinates denote more negative H.
    a = np.genfromtxt(INPUTS / "vector_caps.csv", delimiter=",", names=True)
    x = 1 - (a["horizontal"] - 157.701) / 559.26
    left, right = a["cap_lower"], a["cap_upper"]
    y = -6000 * ((left + right) / 2 - 77.601) / 411.3
    w = 3000 * (left - right) / 411.3
    assert np.all(w > 0)
    data = {}
    for t in TEMPS:
        ok = a["T"] == t
        data[t] = x[ok], y[ok], w[ok]
    return data


def data(mode="full"):
    if mode not in ("full", "old", "just_widths", "rounded", "visible", "vector"):
        raise ValueError(mode)
    earlier = observations()
    new = vector()
    result = {}
    for t, k in zip(TEMPS, NAMES):
        u, _, v, b = earlier[k]
        x, y, w = new[t]
        assert np.max(abs(x - u)) < 0.0005
        if mode == "old" or (t == 1121 and mode != "vector"):
            x, y, w = u, v, b
        elif mode == "just_widths":
            x, y, w = u, v, np.where(np.isfinite(b), b, w)
        elif mode == "rounded":
            w = abs(y) * (0.03 if t == 1176 else 0.05)
        elif mode == "visible":
            w = np.where(np.isfinite(b), w, np.nan)
        result[t] = (x, y, w)
    return result


def audit():
    rows = []
    old = data("old")
    for t, (x, y, b) in vector().items():
        xo, yo, bo = old[t]
        for i in range(len(x)):
            rows.append(
                [
                    t,
                    i + 1,
                    xo[i],
                    yo[i],
                    bo[i],
                    x[i],
                    y[i],
                    b[i],
                    b[i] / abs(y[i]),
                    int(np.isnan(bo[i])),
                    x[i] - xo[i],
                    y[i] - yo[i],
                    b[i] - bo[i],
                ]
            )
    save(
        "figure",
        "T order old_x old_H old_width x H width fraction recovered dx dH dwidth",
        rows,
    )
    save(
        "observations",
        "T order x H width source",
        [
            [t, i + 1, x, y, w, "table3.2" if t == 1121 else "fig3.3"]
            for t, g in data().items()
            for i, (x, y, w) in enumerate(zip(*g))
        ],
    )


if __name__ == "__main__":
    audit()
