"""Separate the four changes inside the T12_assign diagnostic.

Compute every combination, including inconsistent intermediates. Attribute
endpoint changes by averaging marginal differences over all 24 orderings.
Intermediate configurations are explanatory controls, not candidate fits.
"""

from dataclasses import dataclass
from itertools import product, permutations
import numpy as np
from environments import local, Neighborhood
from context41 import save, read, OUT
from physical_screen import summarize, screen, controls
from auxiliary import pressures


@dataclass(frozen=True)
class Factor(Neighborhood):
    flags: tuple = (False,) * 4

    def part(self, s, a, x, t, grad=True):
        return local(
            s,
            a,
            x,
            t,
            self.z,
            self.thermal,
            self.rule,
            self.determinant,
            grad,
            False,
            self.flags,
        )


def pool():
    return {
        "".join(map(str, q)): Factor(12, True, "assign", flags=q)
        for q in product((0, 1), repeat=4)
    }


def attribute():
    full = read(OUT / "factor_temperatures.csv")
    base = {(q["id"], q["model"]): q for q in full}
    ref = {(q["id"], q["model"]): q for q in read(OUT / "local_temperatures.csv")}

    def shap(x):
        amounts = np.zeros(4)
        for order in permutations(range(4)):
            key = ["0"] * 4
            first = x["0000"]
            for k in order:
                key[k] = "1"
                second = x["".join(key)]
                amounts[k] += (second - first) / 24.0
                first = second
        assert abs(amounts.sum() + x["0000"] - x["1111"]) < 1.0e-7
        return dict(
            initial=x["0000"],
            final=x["1111"],
            block=amounts[0],
            occupancy=amounts[1],
            determinant=amounts[2],
            assignment=amounts[3],
        )

    out = []
    for i, q in [(r["id"], r) for r in full if r["model"] == "study38"]:
        if int(q["n_cations"]) < 3:
            continue
        for k in ["predicted_K", "drive", "gex_Jmol", "Hex_Jmol", "Cpex", "curv_min"]:
            values = {key: float(base[i, key][k]) for key in pool()}
            for key, name in [("0000", "study38"), ("1111", "T12_assign")]:
                assert abs(values[key] - float(ref[i, name][k])) < 1.0e-6
            out.append(dict(id=i, system=q["system"], kind=k, **shap(values)))
    for k in ["predicted_Pa", "excess_mu"]:
        v = {
            r["model"]: float(r[k])
            for r in read(OUT / "factor_vapor.csv")
            if r["ref"] == "piecewise"
        }
        out.append(dict(id="vap", system="LNKC-F", kind=k, **shap(v)))
    save(OUT / "factor_attribution.csv", out)


if __name__ == "__main__":
    ms = {**controls(), **pool()}
    summarize(ms, "factor_")
    screen(ms, "factor_")
    pressures(ms, "factor_")
    attribute()
