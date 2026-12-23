"""Standalone two-mode calculation with Python's standard library only."""

from pathlib import Path
from math import log, sqrt
import csv

root = Path(__file__).resolve().parent
R = 8.314462618
c = 0.23804883145208913
a = 2.665788310364118 / 2.0733543462423385  # PBE0/def2-SVPD, grid 2


def raw(x):
    terms = [(7, a**6, a**-21 - 1, -1), (3, a, a**3 - 1, 1)]
    v = d = 0.0
    for n, r, b, s in terms:
        u = 1 + (r - 1) * x
        p = r * x / u
        z = 1 + b * p**n
        v += s * log(z)
        d += s * b * n * p ** (n - 1) * r / (u**2 * z)
    return (1 - x) * v / 2, ((1 - x) * d - v) / 2


def excess(x, T):
    f0, d0 = raw(c)
    A = f0 / (c * (1 - c))
    B = (d0 - (1 - 2 * c) * A) / (c * (1 - c))
    f, d = raw(x)
    u = (955 + 2718 * x) / (R * T) - A - B * (x - c)
    return f + x * (1 - x) * u, d + (1 - 2 * x) * u + x * (1 - x) * (2718 / (R * T) - B)


def liquidus(x):
    if not 0 <= x <= 1:
        raise ValueError("NaF fraction outside [0,1]")
    lo, hi = 600.0, 1300.0
    for _ in range(60):
        T = (lo + hi) / 2
        f, d = excess(x, T)
        Na = 10847 + T * (156.584 + 0.00495 * T - 23.978 * log(T)) - 107000 / T
        Cs = 3451 + T * (176.219 + 0.008872 * T - 27.372 * log(T))
        da = Na / (R * T) + log(x) + f + (1 - x) * d if x > 0 else -float("inf")
        db = Cs / (R * T) + log(1 - x) + f - x * d if x < 1 else -float("inf")
        if max(da, db) > 0:
            lo = T
        else:
            hi = T
    return (lo + hi) / 2


def main():
    with (root / "results/dft_readings.csv").open() as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        if r["system"] == "NC-F":
            pred = liquidus(float(r["x"]))
            assert abs(pred - float(r["candidate"])) < 1.0e-6
            r["candidate"] = pred
    assert abs(liquidus(c) - 882.9054812250872) < 1.0e-7
    for key in ["working", "included_in_article", "included_with_SP_diagram"]:
        for scope in ["NC-F", "five"]:
            e = [
                abs(float(r["candidate"]) - float(r["observed"]))
                for r in rows
                if r[key] == "True" and scope in ["five", r["system"]]
            ]
            print(
                key,
                scope,
                len(e),
                round(sqrt(sum(v * v for v in e) / len(e)), 4),
                round(max(e), 4),
                sum(v < 10 for v in e),
            )


if __name__ == "__main__":
    main()
