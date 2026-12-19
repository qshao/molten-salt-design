"""Import the locked data and Study 38/39 equations. No changes to upstream data."""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PLAN = ROOT / "research-plan"
MATH = ROOT / "mathematical-thermodynamics"
INPUT = MATH / "overlap36" / "inputs"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(MATH / "solids39"))

from equilibrium import (  # noqa: E402, F401
    DATA,
    IDS,
    MODEL,
    R,
    OPS,
    correction,
    states,
    drives,
    envelope,
    base_H,
    tangent,
    highT,
)
from rubidium36 import assessment  # noqa: E402
from core import upper  # noqa: E402, F401


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def save(p, rows):
    rows = list(rows)
    with p.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def fmt(x):
    return "/".join(f"{v:.12g}" for v in x)


def sp(s, a, x, t):
    return assessment(s, a, x, t)[0]


records = {int(q["id"]): q for q in read(PLAN / "records.csv")}
assert set(IDS) == set(records) and len(IDS) == 391
for i, r in records.items():
    q = DATA[i]
    assert (
        q.s == r["cations"]
        and q.a == r["anion"]
        and abs(q.t - float(r["T_K"])) < 1.0e-7
    )
    assert np.max(abs(np.array(q.x) - np.fromstring(r["feed"], sep="/"))) < 1.0e-9


def scores(ids, errors, tag, panel):
    ids = list(ids)
    e = np.array(errors, dtype=float)
    assert len(e) == len(ids) and np.isfinite(e).all()
    groups = {}
    widths = []
    for i, v in zip(ids, e):
        q = DATA[i]
        groups.setdefault(q.s + "-" + q.a, []).append(abs(v))
        if np.isfinite(q.width):
            widths.append(abs(v) - q.width)
    peaks = sorted([(max(v), k) for k, v in groups.items()], reverse=True)
    return dict(
        panel=panel,
        model=tag,
        n=len(e),
        systems=len(groups),
        rms_K=np.mean(e**2) ** 0.5,
        equal_system_rms_K=np.mean([np.mean(np.square(v)) for v in groups.values()])
        ** 0.5,
        peak_K=max(abs(e)),
        peak_id=ids[np.argmax(abs(e))],
        worst_three=" ".join(f"{k}={v:.4f}" for v, k in peaks[:3]),
        above40=int((abs(e) > 40).sum()),
        below10=int((abs(e) < 10).sum()),
        all_pass=sum(p < 10 for p, k in peaks),
        widths=len(widths),
        inside=sum(v <= 0 for v in widths),
        max_outside_K=max([0.0] + widths) if widths else "",
    )
