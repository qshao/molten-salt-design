"""A single expression family shared by all Cs-bearing ternaries."""

# ruff: noqa: E402
from dataclasses import dataclass
from pathlib import Path
from itertools import product, permutations
import csv
import sys
from contextlib import contextmanager, ExitStack
from unittest.mock import patch
import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "symbolic_grammar"
sys.path.insert(1, str(PRIOR))
import grammar33 as g
import screen33 as sc
import bounds33 as bd


def save(name, cols, rows):
    with (HERE / "results" / (name + ".csv")).open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow(cols.split())
        out.writerows(rows)


def read(name):
    with (HERE / "results" / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


# The fraction of squared descriptor norm orthogonal to uniform response.
DESCRIPTORS = {"field": g.D**-2, "softness": g.AC * g.D**-2, "spring": g.SPRING}


def contrast(v):
    a = v[g.IDS]
    return ((a - a.mean(1, keepdims=True)) ** 2).sum(1) / (a * a).sum(1)


WEIGHT = {k: contrast(v) for k, v in DESCRIPTORS.items()}
# First branch describes a distortion or split charge. Second is an
# undistorted reference or a charge-relieved alternative.
PAIRS = [(a, "zero") for a in ("shared", "cloud", "wall", "charge")] + [
    (a, "charge") for a in ("shared", "cloud", "wall")
]
GATES = ("all", "rich", "crowded")
ORDER = {"physical": (0, 1, 2), "mean": (3, 3, 3), "equal": (4, 4, 4)}
ORDER.update(
    {"swap" + "".join(map(str, p)): p for p in permutations(range(3)) if p != (0, 1, 2)}
)


@dataclass(frozen=True)
class Rule:
    a: str
    b: str
    descriptor: str
    gate: str
    regime: str
    source: int

    @property
    def label(self):
        return f"{self.gate}*{self.regime}({self.a},{self.b},{self.descriptor})"

    @property
    def prior(self):
        w = WEIGHT[self.descriptor]
        return float(
            w[self.source] if self.source < 3 else w.mean() if self.source == 3 else 0.5
        )

    def energy(self, f, t):
        a, b = g.leaf(f, self.a, 900.0)[0], g.leaf(f, self.b, 900.0)[0]
        p = self.prior
        if self.regime == "fixed":
            u = p * a + (1 - p) * b
            return u, u, 0.0
        rt = g.R * t
        la = np.log(p) - a / rt
        lz = np.logaddexp(la, np.log1p(-p) - b / rt)
        q = np.exp(la - lz)
        return -rt * lz, q * a + (1 - q) * b, q * (1 - q) * (a - b) ** 2 / (rt * t)


STRUCTURES = list(product(PAIRS, DESCRIPTORS, GATES, ("fixed", "thermal")))
TREES = [g.Tree("leaf", "zero")] + [
    Rule(a, b, key, gate, r, k) for (a, b), key, gate, r in STRUCTURES for k in range(5)
]
N = len(TREES)


def nodes(j, mode="physical"):
    return tuple(1 + (j - 1) * 5 + s for s in ORDER[mode]) if j else (0, 0, 0)


def model(j, mode="physical"):
    return g.network(nodes(j, mode), f"{mode}_{j}")


def label(j):
    return TREES[nodes(j)[0]].label if j else "trace"


def catalog():
    save(
        "weights",
        "descriptor L N K C LNC LKC NKC mean",
        [[k, *v, *WEIGHT[k], WEIGHT[k].mean()] for k, v in DESCRIPTORS.items()],
    )
    save(
        "catalog",
        "id label first second descriptor gate regime",
        [[0, "trace", "zero", "zero", "none", "all", "fixed"]]
        + [
            [j, label(j), a, b, k, gate, r]
            for j, ((a, b), k, gate, r) in enumerate(STRUCTURES, 1)
        ],
    )


@contextmanager
def installed():
    # Inject the new catalog only for the lifetime of this solver context.
    with ExitStack() as stack:
        for module in (g, sc, bd):
            stack.enter_context(patch.object(module, "TREES", TREES))
        stack.enter_context(patch.object(sc, "N", N))
        stack.enter_context(patch.object(sc, "save", save))
        yield


if __name__ == "__main__":
    catalog()
    with installed():
        sc.main()
