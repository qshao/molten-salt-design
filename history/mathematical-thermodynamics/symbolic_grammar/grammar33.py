"""Descriptor inputs, finite mechanistic nodes and a typed Gibbs expression tree."""

# ruff: noqa: E402,F401
from pathlib import Path
import csv
from itertools import combinations
from dataclasses import dataclass, replace
from functools import lru_cache
import sys as runtime
import numpy as np

HERE = Path(__file__).resolve().parent
runtime.path.insert(1, str(HERE.parent / "melting_events"))
from models31 import (
    MAIN,
    Model,
    Context,
    Response,
    full,
    R,
    feed,
    FEED,
    pressure,
    highest,
    at_tie,
)
from shell30 import AF, AC, CN, D, SPRING, EH, states, static, vib, binary_scale
from pathscores import PANELS
from panels28 import arrays

SYS = ("LNC", "LKC", "NKC")
IDS = np.array([["LNKC".index(k) for k in s] for s in SYS])


def save(name, columns, rows):
    with (HERE / "results" / (name + ".csv")).open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(columns.split())
        w.writerows(rows)


def read(name):
    with (HERE / "results" / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


# Layer 1. Distances are in atomic units in all response formulas.
def descriptors():
    return np.column_stack([D, AF, AC, SPRING, CN, D**-2, AF / D**2, AC / D**2])


# Layer 2. One contact with each member and a pure-state subtraction.
TERMS = ("shared", "cloud", "charge", "pair", "wall", "vib")


@lru_cache(None)
def index_of_shell(face):
    n = states(3, False)[0]
    target = np.eye(4)[IDS[face]].sum(0)
    return np.flatnonzero((n == target).all(1)).item()


@lru_cache(None)
def static_energy(face, key):
    return float(static(3, key, False)[index_of_shell(face)])


def leaf(face, key, t):
    if key == "zero":
        return 0.0, 0.0, 0.0
    if key == "vib":
        n = np.eye(4)[IDS[face]]

        # Pure-shell harmonic correction using identical numbers of contacts.
        def mode(k):
            u = (EH / R) * np.sqrt(k / (3 * EH * 18.998403 * 1822.88849)) / (2 * t)
            return (
                3
                * R
                * np.array(
                    [
                        t * np.log(np.sinh(u) / u),
                        t * (u / np.tanh(u) - 1),
                        (u / np.sinh(u)) ** 2 - 1,
                    ]
                )
            )

        k = n @ SPRING
        return tuple(mode(k.sum()) - sum(mode(3 * s) for s in k) / 3)
    g = static_energy(face, key)
    return g, g, 0.0


# Layer 3. Sum independent mechanisms or marginalize mutually exclusive states.
@dataclass(frozen=True)
class Tree:
    op: str
    a: str
    b: str = "zero"
    gate: str = "all"

    @property
    def text(self):
        if self.a == "zero":
            return "trace"
        body = self.a if self.op == "leaf" else f"{self.op}({self.a},{self.b})"
        return body if self.gate == "all" else f"{self.gate}*{body}"

    @property
    def cost(self):
        return (self.a != "zero") + 2 * (self.op != "leaf") + int(self.gate != "all")

    def energy(self, face, t):
        g, h, c = leaf(face, self.a, t)
        if self.op == "leaf":
            return g, h, c
        b, j, d = leaf(face, self.b, t)
        if self.op == "sum":
            return g + b, h + j, c + d
        assert self.op == "mix"
        rt = R * t
        logz = np.logaddexp(-g / rt, -b / rt)
        p = np.exp(-g / rt - logz)
        return (
            rt * (np.log(2) - logz),
            p * h + (1 - p) * j,
            p * c + (1 - p) * d + p * (1 - p) * (h - j) ** 2 / (rt * t),
        )


GATES = ("all", "rich", "isolated", "crowded", "small", "middle", "mixed")


def grammar():
    yield Tree("leaf", "zero")
    for gate in GATES:
        for a in TERMS:
            yield Tree("leaf", a, gate=gate)
            yield Tree("mix", a, "zero", gate)
        for a, b in combinations(TERMS, 2):
            if {a, b} != {"cloud", "shared"}:
                yield Tree("sum", a, b, gate)
            yield Tree("mix", a, b, gate)


TREES = sorted(grammar(), key=lambda q: q.cost)
N = len(TREES)
assert len({e.text for e in TREES}) == N


def weight(face, gate, x):
    """Probabilities of an unlike triplet and a three-contact environment.
    Derivatives are ordinary ambient derivatives valid in tangent directions.
    """
    u, v, c = IDS[face]
    eye = np.eye(4)
    a, b, z = [x[..., i] for i in (u, v, c)]
    p = 6 * a * b * z
    dp = 6 * (
        (b * z)[..., None] * eye[u]
        + (a * z)[..., None] * eye[v]
        + (a * b)[..., None] * eye[c]
    )
    if gate == "all":
        return p, dp
    if gate == "mixed":
        y = 1 - a - b
        w = 1 - (1 - a) ** 3 - (1 - b) ** 3 + y**3
        dw = 3 * (
            ((1 - a) ** 2 - y * y)[..., None] * eye[u]
            + ((1 - b) ** 2 - y * y)[..., None] * eye[v]
        )
    else:
        i = {"small": u, "middle": v}.get(gate, c)
        s = x[..., i]
        w = 1 - (1 - s) ** 3
        deriv = 3 * (1 - s) ** 2
        if gate == "isolated":
            w = 1 - w
            deriv = -deriv
        if gate == "crowded":
            w = s * s * (3 - 2 * s)
            deriv = 6 * s * (1 - s)
        dw = deriv[..., None] * eye[i]
    return p * w, dp * w[..., None] + p[..., None] * dw


def factor(face, gate, x):
    p, d = weight(face, gate, x)
    return p, p[..., None] + d - (x * d).sum(axis=-1, keepdims=True)


def residual(model, x, t):
    b = np.zeros(3)
    mu = np.zeros(4)
    for f, idx in enumerate(model.nodes):
        if idx == 0:
            continue
        expr = TREES[idx]
        p, m = factor(f, expr.gate, x)
        e = np.asarray(expr.energy(f, t))
        b += p * e
        mu += m * e[0]
    return b, mu


class Point(Response):
    def point(self, x, t):
        return residual(self.case, full(x, self.sys), float(t))


class Basis(Context):
    def build(self, x, second=False):
        q = super().build(x, second)
        if isinstance(q, Response):
            return Point(self, q.b, np.asarray(x))
        return q


@dataclass(frozen=True)
class Network(Model):
    nodes: tuple = (0, 0, 0)

    def crust(self, sys, method="kohler"):
        c = super().crust(sys, method)
        return replace(c, model=Basis(c.model.m, self))


def network(nodes, name="graph"):
    return Network(name, key="graph", nodes=tuple(int(i) for i in nodes))


def inputs():
    save(
        "descriptors",
        "salt r_bohr alpha_F alpha_cation spring odds field displacement softness",
        [[k, *z] for k, z in zip("LNKC", descriptors())],
    )
    save(
        "grammar",
        "id expression cost op left right gate",
        [[i, q.text, q.cost, q.op, q.a, q.b, q.gate] for i, q in enumerate(TREES)],
    )
    save(
        "leaves",
        "system term T G H Cp",
        [
            [s, a, t, *leaf(f, a, t)]
            for f, s in enumerate(SYS)
            for a in TERMS
            for t in (650.0, 900.0, 1150.0)
        ],
    )


if __name__ == "__main__":
    inputs()
