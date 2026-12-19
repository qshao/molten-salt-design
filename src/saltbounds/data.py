"""Composition is LiCl mole fraction. Temperatures are kelvin after ingestion."""

import csv
from fractions import Fraction as F
from importlib.resources import files
from pathlib import Path
import json


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def load_json(path):
    def unique(entries):
        require(len(entries) == len(dict(entries)), "duplicate JSON field")
        return dict(entries)

    return json.loads(
        Path(path).read_text(),
        parse_float=F,
        object_pairs_hook=unique,
        parse_constant=lambda v: F(v),
    )


def observations():
    with files("saltbounds").joinpath("basin.csv").open() as f:
        records = list(csv.DictReader(f))
    out = {
        r["id"]: (1 - F(r["kcl_mol_percent"]) / 100, F(r["liquidus_C"]) + F("273.15"))
        for r in records
    }
    require(
        len(records) == len(out) == 14, "expected 14 separate interior observations"
    )
    require(all(0 < x < 1 and 602 < t < 1098 for x, t in out.values()), "out of range")
    return out


def primaries():
    """Last crystal from the separate liquidus columns of Basin et al."""
    with files("saltbounds").joinpath("basin.csv").open() as f:
        return {
            r["id"]: ("KCl", "LiCl").index(r["primary"]) for r in csv.DictReader(f)
        }
