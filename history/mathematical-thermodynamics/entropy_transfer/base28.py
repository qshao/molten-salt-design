"""Local I/O and frozen parent calculations. Write only to this study."""

from pathlib import Path
import sys
import csv
import numpy as np

HERE = Path(__file__).resolve().parent
IN = HERE / "inputs"
OUT = HERE / "results"
PRIOR = HERE.parent / "consistency_limits"
sys.path.insert(1, str(PRIOR))
from base27 import R as R  # noqa: E402

# base27 inserts the inherited script path first. Keep local imports first.
sys.path.insert(0, str(HERE))


def save(name, fields, rows, folder=OUT):
    folder.mkdir(exist_ok=True)
    columns = fields.split() if isinstance(fields, str) else fields
    with (folder / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns)
        for row in rows:
            if len(row) != len(columns):
                raise ValueError((columns, row))
            w.writerow(row)


def read(name, folder=OUT):
    with (folder / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def metrics(e):
    """RMS, mean signed, mean absolute, top-three absolute and maximum absolute."""
    e = np.asarray(e)
    a = np.sort(abs(e))
    assert np.isfinite(a).all() and e.ndim == 1 and len(e)
    return np.mean(e**2) ** 0.5, e.mean(), a.mean(), a[-3:].mean(), a[-1]


SCORE = "rms bias mae top3 peak"
