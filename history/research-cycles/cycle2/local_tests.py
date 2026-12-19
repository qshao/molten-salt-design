"""Shape and invariant diagnostics for the best tail and matched controls."""

from physical_screen import controls, catalog
from shapes import run
from phases import invariants, bounds

KEYS = ["T12_assign", "T12_diff", "T12_three", "M12_assign", "T6_diff", "no_det"]

if __name__ == "__main__":
    pool = catalog()
    tests = {**controls(), **{k: pool[k] for k in KEYS}}
    invariants(tests, "local_")
    bounds(tests, "local_")
    run(tests, "local_")
