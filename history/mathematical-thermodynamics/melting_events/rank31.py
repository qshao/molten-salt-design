"""Apply inherited matched panel, heat and invariant controls, including print ambiguity."""

import csv
from models31 import ALL, save, compare, HERE
from phase31 import EXAMPLES


def main():
    stats, details, ties, calor = [], [], [], []
    with open(HERE / "results/screen.csv") as f:
        r = list(csv.DictReader(f))
    for v in sorted(r, key=lambda u: u["model"] not in EXAMPLES):
        k = v["model"]
        if not int(v["pass_PH"]) and k not in EXAMPLES:
            continue
        print(k, flush=True)
        stats.append(compare(ALL[k], details, ties, calor))
        save(
            "scores",
            "name count rms peak alt_count alt_rms alt_peak ties inv_rms inv_peak hot low kind host host_rms host_peak cp cp_rms cp_peak drive_check",
            stats,
        )
        save("panels", "name sys cut a b c obs pred residual", details)
        save("ties", "name sys branch status kind T spill a b c d", ties)
        save("calorimetry", "name series n prediction observation rms peak", calor)


if __name__ == "__main__":
    main()
