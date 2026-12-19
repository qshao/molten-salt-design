"""Smooth feature gates with one high-field caloric response and entropy tests."""

from functools import lru_cache
from dataclasses import dataclass
from itertools import product
import multiprocessing as mp
import os
import numpy as np
from cage36 import Cage, Inputs, run
from gates36 import scales
from orientation36 import center
from ladder35 import R, save, ANIONS
from experiment36 import (
    COLUMNS,
    PRIMARY,
    CONTROL,
    compare,
    key,
    TAG,
    guard,
    DETAIL,
    residuals,
    scores,
    PAIRS,
    PANEL,
    BIN,
)


def activate(y, power):
    if not power:
        return (y > 1.0).astype(float)
    num = y**power
    return num / (1 + num)


@dataclass(frozen=True)
class Blend:
    exponent: int = 12
    high: int = 12
    strain: str = "axis"
    field: str = "bare"
    low: str = "fusion"
    release: str = "field"
    entropy: str = "frozen"
    params: Inputs = Inputs()
    z: int = 6

    @property
    def key(self):
        return f"{self.strain}_{self.field}_{self.low}_{self.exponent}x{self.high}_{self.release}_{self.entropy}"

    @property
    def core(self):
        return Cage(
            0, self.strain, self.field, "together", params=self.params, z=self.z
        )

    def state(self, s, a, x, t):
        return run(s, a, x, t, self.core, extra=self.response(s, a, t))

    def __call__(self, s, a, x, t):
        return run(s, a, x, t, self.core, False, (self.response(s, a, t, False),))[0]

    def response(self, s, a, t, full=True):
        return response(t, *store(s, a, self), full=full)


@lru_cache(32768)
def store(s, a, law):
    z = law.z
    A, b, p, t, ideal, h = scales(s, a, law.core)
    thermal = R * t
    medium = activate(A / (h if law.low == "fusion" else 3 * thermal), law.exponent)
    strong = activate(p / thermal, law.high)
    lock = activate(np.maximum(0.0, b - A) / thermal, law.high)
    # One relative orientation in z locked. The compensating branch
    # can instead have two coexisting radial configurations.
    g = 1.0 / z
    out = {
        "off": 0.0 * A,
        "lock": -lock * np.log(g),
        "frozen": -lock * np.log(g) - (1 - lock) * np.log(2.0),
        "mobile": -np.log(g * lock + 2 * (1 - lock)),
        "gain": -(1 - lock) * np.log(2.0),
        "universal": -np.log(g) * np.ones_like(A),
    }
    sc = out[law.entropy] * strong
    collective = np.ones_like(A)
    Eh = {"field": b, "work": A, "none": 0.0 * A, "same": A}[law.release]
    if law.release == "same":
        collective *= 0.0
    # Dense soft formulas never transfer a pure-reference term.
    np.fill_diagonal(sc, 0.0)
    k0 = (1 - strong) * (1 - medium) + strong * lock
    k1 = medium * (1 - strong)
    k2 = strong * (1 - lock)
    k0 += k2 * (1 - collective)
    k2 *= collective
    args = (
        (k0 * z, A / z, np.log(2.0)),
        (k1, A, z * np.log(2.0)),
        (k2, Eh, z * np.log(z - 1)),
    )
    return args, sc


def response(t, args, sc, full=True):
    if not full:
        return R * t * sc + sum(center(t, *v, full=False) for v in args)
    resp = [center(t, *v) for v in args]
    g, h, c = map(sum, zip(*resp))
    return g + R * t * sc, h, c


def library():
    for p, q in [
        (0, 0),
        (6, 6),
        (12, 12),
        (36, 36),
        (6, 36),
        (12, 36),
        (6, 0),
        (12, 0),
    ]:
        for f, s, cut, m, k in product(
            ["bare", "mutual"],
            ["local", "shared", "axis"],
            ["fusion", "elastic"],
            ["field", "same", "work"],
            ["off", "lock", "frozen", "mobile", "gain", "universal"],
        ):
            if p == 0 and k == "mobile":
                continue
            yield Blend(p, q, s, f, cut, m, k)


LIB = CONTROL + list(library())
LOOKUP = {q.key: q for q in LIB}
assert len(LIB) == len(LOOKUP)


def scopes():
    catalog = {
        "whole": lambda q: True,
        "no_entropy": lambda q: q.entropy == "off",
        "high_entropy": lambda q: q.entropy in ("frozen", "mobile"),
        "no_release": lambda q: q.release == "same",
        "sharp": lambda q: q.exponent == 0,
        "soft": lambda q: q.high == q.exponent and q.exponent != 0,
        "continuous": lambda q: q.high != 0 and q.exponent != 0,
        "smooth_low": lambda q: q.high == 0 and q.exponent != 0,
        "bare": lambda q: q.field == "bare",
        "equal": lambda q: q.high == q.exponent,
        "simple": lambda q: (
            q.field == "bare"
            and q.strain == "axis"
            and q.low == "fusion"
            and q.release == "field"
            and q.entropy == "frozen"
            and q.high == q.exponent
        ),
        "symmetric": lambda q: q.strain == "local",
    }
    return {
        name: np.array([not isinstance(q, Blend) or test(q) for q in LIB])
        for name, test in catalog.items()
    }


PLANS = PRIMARY + [
    ("tail", PANEL, "group", "tail", BIN),
    ("tail4", PANEL[:4], "group", "tail", BIN),
]


def compute(law):
    # Guard only with known pure references. Unbracketed predictions over
    # reserved compositions are flagged separately from these stability tests.
    return residuals(law), guard(law)


def trial():
    print("models", len(LIB), flush=True)
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        data = list(pool.imap(compute, LIB, chunksize=2))
    e = np.stack([a for a, b in data])
    valid = np.array([not any(row[-1] for row in b) for a, b in data])
    print(
        "eligible",
        valid.sum(),
        "out of",
        len(valid),
        "missing",
        np.sum(valid & ~np.isfinite(e).all(1)),
        flush=True,
    )
    save(
        "smooth_guards",
        "law system anion n curvature entropy capacity fail",
        [r for a, b in data for r in b],
    )
    rec = []
    tab = []
    for j, (law, er) in enumerate(zip(LIB, e)):
        tab.extend(scores(er, [j, key(law), int(valid[j])]))
        rec.append([key(law), *er])
    save("smooth_scores", "id_law law eligible " + COLUMNS, tab)
    save("smooth_errors", "law " + " ".join("e" + str(i) for i in range(len(TAG))), rec)
    folds, sm = compare({}, LIB, e, valid, scopes(), PLANS)
    save(
        "smooth_folds",
        "plan scope split block id_law law max_ratio mean_ratio eligible_labels",
        folds,
    )
    save("smooth_transfer", "plan scope split block " + COLUMNS, sm)
    full = {q[5] for q in folds if q[2] == "full" and q[0] in ("curves", "tail", "all")}
    details = []
    diag = []
    for law in LIB:
        if key(law) in full:
            residuals(law, details)
            if not isinstance(law, Blend):
                continue
            for s in PAIRS:
                for a in ANIONS:
                    args, sc = store(s, a, law)
                    w = [z[0][0, 1] for z in args]
                    w[0] /= law.z
                    diag.append(
                        [
                            key(law),
                            s,
                            a,
                            *w,
                            sc[0, 1],
                            *law.state(s, a, [0.5, 0.5], 1000.0)[1:4],
                        ]
                    )
    save("smooth_points", DETAIL, details)
    save(
        "smooth_decisions", "law system anion weak concerted high penalty G H Cp", diag
    )
    print([q[5] for q in folds if q[1] == "whole" and q[2] == "full"])


if __name__ == "__main__":
    trial()
