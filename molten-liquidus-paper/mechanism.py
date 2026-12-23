"""Resolve the NaF log activity change into the three terms of Eq. 10b.

Each term is projected separately before taking the partial molar quantity.
Only the log activity contributions add. Temperatures solve the full
saturation equation at the plotted compositions.
"""
import csv
from math import log, sqrt
from pathlib import Path

from calculator import historical as calc

OUT = Path(__file__).resolve().parent / "results"


def contributions(x, m):
    p = calc.LIQUIDS["NC-F"]
    c = p["x_e"]
    a, b = p["distance_angstrom"]
    r = a / b
    ka, kb = p["shell_stiffness"]
    j = 0.5 * log((ka + kb) / (2 * sqrt(ka * kb)))

    def partial(term):
        def w(t):
            return term(t) / (t * (1 - t))

        at_c = w(calc.Jet(c, 1))
        y = calc.Jet(x, 1)
        f = term(y) - y * (1 - y) * (at_c.v + (y - c) * at_c.d)
        return f.v + (1 - x) * f.d

    first = partial(lambda y: j * calc.balanced(y, 1 / r))
    second = partial(lambda y: -m * j * calc.balanced(y, r))
    volume = partial(lambda y: 3 * log(1 / r) * ((1-y)*y**16 - y*(1-y)**27))
    total = calc.correction("NC-F", calc.Jet(x, 1), m)
    q = total.v + (1 - x) * total.d
    if abs(first + second + volume - q) > 1e-12:
        raise ValueError("Projected contributions do not reproduce q_NaF")
    return dict(restriction=first, release=second, volume=volume,
                f=total.v, derivative_part=(1-x)*total.d, q=q)


def main():
    with (OUT / "expanded_states.csv").open() as source:
        rows = list(csv.DictReader(source))
    records = []
    for row in rows:
        if row["system"] != "NC-F":
            continue
        for m in (3, 2):
            x = float(row["x"])
            t = calc.liquidus("NC-F", x, m)
            if m == 3 and abs(t - float(row["T"])) > 1e-8:
                raise ValueError(row["id"])
            records.append(dict(id=row["id"], basis="plotted", m=m, x=x,
                                **contributions(x, m), T=t,
                                shift=t-float(row["strain"]), error=t-float(row["observed"])))
    # Table 2 combines the two readings at 40 mol%. Keep these activities
    # separate from the 35 observations used to score the liquidus.
    for m in (3, 2):
        records.append(dict(id="57/69", basis="common", m=m, x=0.4,
                            **contributions(0.4, m)))
    with (OUT / "mechanism.csv").open("w", newline="") as stream:
        table = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(records)


if __name__ == "__main__":
    main()
