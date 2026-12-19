"""Common temperature scores. A pass is strictly below the target."""

from collections import defaultdict
from math import isfinite, sqrt
from statistics import mean
import csv
from .data import require


def scores(errors, width=None):
    values = list(map(float, errors))
    require(values and all(isfinite(x) for x in values), "missing or nonfinite errors")
    result = dict(
        n=len(values),
        rms=sqrt(mean(x * x for x in values)),
        worst=max(map(abs, values)),
        strict=sum(abs(x) < 10 for x in values),
        above40=sum(abs(x) > 40 for x in values),
    )
    if width is not None:
        widths = list(map(float, width))
        require(
            len(widths) == len(values)
            and all((isfinite(w) and w >= 0) or w != w for w in widths),
            "bad measurement widths",
        )
        result.update(
            widths=sum(isfinite(w) for w in widths),
            within=sum(abs(x) <= w for x, w in zip(values, widths) if isfinite(w)),
        )
    return result


def benchmark(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    require(len(rows) == len({r["id"] for r in rows}) == 391, "benchmark IDs")
    output = {}
    for model in ["study38", "SP"]:
        systems = defaultdict(list)
        errors = [float(r[model + "_error_K"]) for r in rows]
        for r, e in zip(rows, errors):
            systems[(r["cations"], r["anion"])].append(e)
        require(len(systems) == 34, "wrong number of systems")
        output[model] = dict(
            **scores(errors, [r["width_K"] for r in rows]),
            system_rms=sqrt(
                mean(mean(x * x for x in group) for group in systems.values())
            ),
            complete=sum(all(abs(x) < 10 for x in group) for group in systems.values()),
        )
    return output
