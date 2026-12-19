"""Independent interval replay of a molecular exclusion without optimization."""

from pathlib import Path
import csv
from fractions import Fraction as F
from mpmath import iv

iv.dps = 45
I = iv.mpf
OUT = Path(__file__).resolve().parents[1] / "results" / "binary"


def load(file):
    with (OUT / (file + ".csv")).open() as h:
        return list(csv.DictReader(h))


def bounds(row):
    assert row["hot"] == "64" and row["cold"] == "65" and row["dt"] == "0"
    delta = 2 * I(row["px"])
    z = (517 - I("236.5") - delta) / 1865 - I(row["dx"])
    w = (703 - I("236.5") + delta) / 1865 + I(row["dx"])
    B = 1290 - (176 - I("19.5") + delta) * 500 / 1302
    A = 1310 - (358 - I("19.5") - delta) * 500 / 1302
    assert A < B and 0 < z < w < 1
    R = I("8.314462618")
    f = (
        10847
        + B * (I("156.584") + I(".00495") * B - I("23.978") * iv.ln(B))
        - 107000 / B
    )
    d = f / (R * B)
    h = I(row["H"]) * (1 / A - 1 / B) / R
    assert d > 0 and h > 0
    return z, w, d, h


def check_one(row, proof):
    z, w, d, t = bounds(row)
    n = int(row["n"])
    equal = row["equal"] == "True"
    l = t / w
    r = t / z
    start = F(0)
    worst = 1.0
    for v in sorted(proof, key=lambda p: p["path"]):
        assert v["path"].startswith("r")
        b = v["path"][1:]
        count = 2 ** len(b)
        j = int("0" + b, 2)
        assert start == F(j, count)
        start = F(j + 1, count)
        lo = l + (r - l) * j / count
        hi = l + (r - l) * (j + 1) / count
        a = [I(v["y" + str(i)]) for i in range(6)]
        assert all(u >= 0 for u in a)
        for m in range(n if equal else 1, n + 1):
            for k in range(m + 1):
                p = iv.exp(m * d) if not k else I(0)
                e = iv.exp(k * lo - m * t)
                f = iv.exp(k * hi - m * t)
                last = k - w * m
                amt = (
                    (a[0] - a[1]) * (p - 1)
                    + a[2] * (z * m - k)
                    + a[3] * (e - 1)
                    + a[4] * (1 - f)
                )
                low = amt + a[5] * last * e
                high = amt + a[5] * last * f
                assert low > 0 and high > 0, (row, v, m, k, low, high)
                worst = min(worst, float(low.a), float(high.a))
    assert start == 1
    return worst


def run():
    tables = {}
    for row in load("solute_proof"):
        tables.setdefault(row["job"], []).append(row)
    checked = []
    for row in load("solute"):
        if int(row["proof"]) == 0:
            continue
        q = tables.pop(row["job"])
        assert len(q) == int(row["proof"])
        gap = check_one(row, q)
        checked.append(
            dict(
                job=row["job"],
                n=row["n"],
                H=row["H"],
                px=row["px"],
                dx=row["dx"],
                equal=row["equal"],
                cells=len(q),
                dual_min=gap,
            )
        )
    assert not tables and checked
    with (OUT / "solute_checked.csv").open("w") as f:
        d = csv.DictWriter(f, fieldnames=list(checked[0]))
        d.writeheader()
        d.writerows(checked)
    print(
        len(checked),
        sum(m["cells"] for m in checked),
        min(m["dual_min"] for m in checked),
    )


if __name__ == "__main__":
    run()
