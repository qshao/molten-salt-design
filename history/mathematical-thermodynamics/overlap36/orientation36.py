"""An explicit internal energy variance on a projected unlike environment."""

import os
from itertools import product
from functools import lru_cache
from dataclasses import dataclass
import multiprocessing as mp
import numpy as np
from scipy.special import expit
from ladder35 import R, save
from cage36 import Cage, Inputs, base, run
from experiment36 import (
    CONTROL,
    PRIMARY,
    COLUMNS,
    TAG,
    scores,
    guard,
    residuals,
    compare,
    key,
    DETAIL,
)
from liquid36 import Law


@dataclass(frozen=True)
class Shell:
    mech: str = "field"
    n: int = 1
    b: int = 5
    degree: int = 6
    strain: str = "shared"
    field: str = "mutual"
    params: Inputs = Inputs()
    z: int = 6

    @property
    def key(self):
        return (
            f"{self.strain}_{self.field}_d{self.degree}_{self.mech}_n{self.n}_b{self.b}"
        )

    @property
    def core(self):
        return Cage(
            self.degree,
            self.strain,
            self.field,
            "together",
            params=self.params,
            z=self.z,
        )

    def state(self, s, a, x, t):
        return run(s, a, x, t, self.core, extra=response(s, a, t, self))

    def __call__(self, s, a, x, t):
        return run(s, a, x, t, self.core, False, (response(s, a, t, self, False),))[0]


@lru_cache(8192)
def excitation(s, a, law):
    _, c0, c1, b = base(s, a, law.core)
    k = base(s, a, law.core)[0]
    A = c0 + c1 / (0.5 * (k[:, None] + k[None, :]))
    e = {
        "field": b,
        "strain": A,
        "joint": np.sqrt(A * b),
        "soft": np.minimum(A, b),
        "off": np.zeros_like(A),
    }[law.mech]
    return law.z / law.n, e * law.n / law.z, law.n * np.log(law.b)


def center(t, mult, h, offset, full=True):
    """Cumulant relative to the random mean at infinite temperature."""
    q = expit(-offset)
    u = h / (R * t) - offset
    g = mult * (q * h - R * t * (np.logaddexp(0.0, u) - np.logaddexp(0.0, -offset)))
    if not full:
        return g
    p = expit(u)
    return g, mult * h * (q - p), mult * h * h * p * (1 - p) / (R * t * t)


def response(s, a, t, law, full=True):
    return center(t, *excitation(s, a, law), full=full)


LIBRARY = [
    Shell(mech, n, b, d, s, f)
    for mech, n, b, d, s, f in product(
        ["field", "strain"],
        [1, 2, 3, 6],
        range(1, 7),
        [0, 2, 6],
        ["local", "shared", "axis"],
        ["bare", "mutual"],
    )
]
BACK = [
    Cage(d, s, f, "together")
    for d, s, f in product([0, 2, 6], ["local", "shared", "axis"], ["bare", "mutual"])
]
LIB = CONTROL + BACK + LIBRARY
INDEX = {i.key: i for i in LIB}
assert len(INDEX) == len(LIB)


def one(law):
    errors = residuals(law)
    stats = guard(law)
    return errors, stats


def trial():
    with mp.Pool(int(os.getenv("STUDY36_WORKERS", "3"))) as pool:
        data = list(pool.imap(one, LIB, chunksize=3))
    e = np.stack([a for a, b in data])
    g = [r for a, b in data for r in b]
    valid = np.array(
        [not any(row[-1] for row in b) and np.isfinite(a).all() for a, b in data]
    )
    print("eligible", valid.sum(), "out of", len(valid), flush=True)
    save("shell_guards", "law system anion n curvature entropy capacity fail", g)
    rec = []
    score = []
    for j, (law, er) in enumerate(zip(LIB, e)):
        score.extend(scores(er, [j, key(law), int(valid[j])]))
        rec.append([key(law), *er])
    save("shell_scores", "id_law law eligible " + COLUMNS, score)
    save("shell_errors", "law " + " ".join("e" + str(i) for i in range(len(TAG))), rec)
    basis = np.array([not isinstance(i, Shell) for i in LIB])
    scope = {"base": basis, "shell": np.ones(len(LIB), bool)}
    for label, f in [
        ("one", lambda i: i.n == 1),
        ("field", lambda i: i.mech == "field"),
        ("elastic", lambda i: i.mech == "strain"),
        ("random", lambda i: i.degree == 0),
        ("bare", lambda i: i.field == "bare"),
        ("local", lambda i: i.strain == "local"),
        ("prior", lambda i: i.mech == "field" and i.b == 5),
    ]:
        scope[label] = np.array(
            [
                isinstance(i, Law)
                or (
                    not isinstance(i, Shell)
                    and label not in ("random", "bare", "local")
                )
                or f(i)
                for i in LIB
            ]
        )
    folds, sm = compare({}, LIB, e, valid, scope, PRIMARY)
    save(
        "shell_folds",
        "plan scope split block id_law law max_ratio mean_ratio eligible",
        folds,
    )
    save("shell_transfer", "plan scope split block " + COLUMNS, sm)
    full = {
        q[5] for q in folds if q[2] == "full" and q[0] in ("curves", "anchor", "all")
    }
    details = []
    for law in LIB:
        if key(law) in full:
            residuals(law, details)
    save("shell_points", DETAIL, details)
    print([q[5] for q in folds if q[1] == "shell" and q[2] == "full"])


if __name__ == "__main__":
    trial()
