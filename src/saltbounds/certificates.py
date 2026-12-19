"""Verify signs on every possible phase split using only revealed temperatures."""

from fractions import Fraction as F
from dataclasses import dataclass
from .data import require
from .kernels import norm, scale
from .thermo import J, R, drive
from itertools import permutations


@dataclass(frozen=True)
class Prediction:
    key: str
    low: F
    high: F

    @property
    def center(self):
        return (self.low + self.high) / 2

    @property
    def radius(self):
        return (self.high - self.low) / 2 + 2


def phase_splits(training, dx):
    """Enumerate possible K-primary sets. Overlap components have at most two feeds here."""
    from itertools import product

    groups = []
    for name in sorted(training, key=training.get):
        if not groups or training[name][0] - training[groups[-1][-1]][0] > 2 * dx:
            groups.append([])
        groups[-1].append(name)
    require(
        all(len(group) <= 2 for group in groups),
        "overlap of three or more training feeds is unsupported",
    )

    def increasing(names):
        return all(
            training[v][1] - training[w][1] <= 4
            for j, v in enumerate(names)
            for w in names[j + 1 :]
        )

    memberships = set()
    for order in product(*(permutations(group) for group in groups)):
        ids = sum(order, ())
        for j in range(len(ids) + 1):
            if increasing(ids[:j][::-1]) and increasing(ids[j:]):
                memberships.add(frozenset(ids[:j]))
    return memberships


def verify(points, proof, train, n, L, extra=None, dx=0, B=0, U=800):
    seq = []
    for i, s, sign, m in proof["multipliers"]:
        require(
            i in train and sign in [-1, 1] and (m > 0) and (s in (0, 1)),
            "failed i in train and sign in [-1, 1] and (m > 0) and (s in (0, 1))",
        )
        if sign < 0:
            require(
                s == int(train.index(i) >= n), "failed s == int(train.index(i) >= n)"
            )
        x, t = points[i]
        seq.append((sign * m, x - sign * (2 * s - 1) * dx, s, t + sign * 2))
    require(seq, "empty dual certificate")
    j = max(range(len(seq)), key=lambda j: abs(seq[j][0] * scale(*seq[j][1:3])))
    if extra is not None:
        seq.append(extra)
    d = sum(m * scale(x, s) for m, x, s, t in seq)
    m, x, s, t = seq[j]
    z = m - d / scale(x, s)
    require(z * m > 0, "failed z * m > 0")
    seq[j] = (z, x, s, t)
    width = norm([(m, x, s) for m, x, s, t in seq])
    rhs = sum(J(m) * drive(s, x, t) for m, x, s, t in seq)
    if B:
        require(B >= 0 and 600 <= U <= 1100, "failed B >= 0 and 600 <= U <= 1100")
        rhs -= J(sum(abs(m) * B * abs(1 / F(t) - 1 / F(U)) / R for m, x, s, t in seq))
    require(rhs > J(L * width), "failed rhs > J(L * width)")
    return float((rhs - J(L * width)).a)


def certify(case, training, xobs, *, L=24, dx=0, B=0, U=800):
    """Verify a stored proof. No held temperature is accepted as a parameter."""
    name = case["key"]
    require(
        name not in training
        and set(case["train"]) == set(training)
        and len(case["train"]) == len(training),
        "invalid withheld set",
    )
    require(L == case["L"] and L > 0 and B >= 0 and 600 <= U <= 1100, "wrong scenario")
    require(
        dx >= 0
        and dx < xobs < 1 - dx
        and all(dx < x < 1 - dx and 602 < t < 1098 for x, t in training.values()),
        "outside domain",
    )
    ids = sorted(training, key=training.get)
    cuts = [c["n"] for c in case["cases"]]
    require(
        all(type(j) is int and 0 <= j <= len(ids) for j in cuts)
        and len(cuts) == len(set(cuts)),
        "invalid split index",
    )
    require(
        {frozenset(ids[:j]) for j in cuts} == phase_splits(training, dx),
        "incomplete phase assignments",
    )
    margins = []
    lows = []
    highs = []
    for scenario in case["cases"]:
        n = scenario["n"]
        if "excluded" in scenario:
            margins.append(
                verify(training, scenario["excluded"], ids, n, L, dx=dx, B=B, U=U)
            )
            continue
        low = 600
        high = 600
        require(
            [r["target"][:2] for r in scenario["interval"]]
            == [[0, -1], [0, 1], [1, -1], [1, 1]],
            "failed [r['target'][:2] for r in scenario['interval']] == [[0, -1], [0, 1], [1, -1], [1, 1]]",
        )
        for p in scenario["interval"]:
            s, sg, T = p["target"]
            require(
                all(
                    i in training and j in (0, 1) and d in (-1, 1) and w > 0
                    for i, j, d, w in p["multipliers"]
                ),
                "invalid multiplier metadata",
            )
            t = T + sg * F(".0002")
            if t <= 600:
                if sg < 0:
                    continue
                t = F(600)
            require(t < 1100, "failed t < 1100")
            margins.append(
                verify(
                    training,
                    p,
                    ids,
                    n,
                    L,
                    (-sg, xobs + sg * (2 * s - 1) * dx, s, t),
                    dx,
                    B,
                    U,
                )
            )
            if sg < 0:
                low = max(low, t)
            else:
                high = max(high, t)
        require(600 <= low < high < 1100, "failed 600 <= low < high < 1100")
        lows.append(low)
        highs.append(high)
    require(lows, "no admissible split")
    a = min(lows)
    b = max(highs)

    return Prediction(name, F(a), F(b))
