"""Compare two temperatures on the saved scenario grid with no external packages."""

import csv
from pathlib import Path
from predict import amplitude, COEFFICIENTS


def changes(model, table, key, target):
    saved = COEFFICIENTS[model]
    delta = {}
    try:
        with (Path(__file__).parent / "results" / table).open() as stream:
            for row in csv.DictReader(stream):
                if row[key] != target:
                    continue
                # The static energy cancels from the heat capacity.
                COEFFICIENTS[model] = (0, float(row["h"]), float(row["J"]))
                delta[int(row["i"]), int(row["j"])] = (
                    amplitude(950, model)[2] - amplitude(800, model)[2]
                )
    finally:
        COEFFICIENTS[model] = saved
    assert len(delta) == 441
    print(model, "min, center, max", min(delta.values()), delta[10, 10], max(delta.values()))
    return delta.values()


if __name__ == "__main__":
    rotor = changes("rotor", "rotors.csv", "z", "0")
    mean = changes("mean", "stress.csv", "name", "mean")
    assert max(rotor) < 0 < min(mean)
    print("Per-temperature absolute error for disjoint ranges below", (min(mean) - max(rotor)) / 4)
