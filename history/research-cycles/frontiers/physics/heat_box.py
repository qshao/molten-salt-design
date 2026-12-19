"""Replace the inherited thermal model by bounds on partial mixing enthalpies."""

from dataclasses import dataclass
from functools import lru_cache
import json
from mixed import (
    Trial,
    Mixture,
    DATA,
    N,
    OUT,
    I,
    IR,
    ip,
    diff,
    inv,
    drives,
    feed,
    temp,
    exp,
    log,
    hull,
    plus,
    minus,
    up,
    down,
    central,
    state,
    pd,
)


@lru_cache(None)
def solid(i, lo, hi):
    t = temp(i) + I([lo, hi])
    if i == 15:
        return inv(N, t)
    return minus(state(i, t), diff(DATA[i].s, t))


@lru_cache(None)
def field(i, lo, hi, energy):
    assert int(8 * lo) == 8 * lo and int(8 * hi) == 8 * hi
    vals = []
    slabs = (
        [(lo, hi)]
        if lo == hi
        else [(j / 8, (j + 1) / 8) for j in range(int(8 * lo), int(8 * hi))]
    )
    for a, b in slabs:
        t = temp(i) + I([a, b])
        g = solid(i, a, b)
        pad = I([-1, 1]) * energy * (1 / temp(15) - 1 / t) / IR
        vals.append([v + pad for v in g])
    return [hull(v) for v in zip(*vals)]


@dataclass(frozen=True)
class Bounded(Trial):
    energy: int = 5000

    @property
    def assumed(self):
        return self.energy

    def fields(self):
        T = temp(15)
        U = temp(751) - 10 - I(self.px) * 500 / 408
        p = field(15, self.lo, self.hi, self.energy)
        drift = self.energy * (1 / T - 1 / U) / IR
        upper = plus(p, [drift] * 3)
        # At U the upper-drive threshold is itself obtained by solving the
        # solid inequalities, including the active Cs-rich composition cap.
        u = exp(-24770 / (IR * U))
        assert u < I(".05")
        r = log(1 - u)
        c = I(".25")
        v0 = exp(r - 10448 / (IR * U))
        v = (
            log(1 - c) + c * (log(c) + 10448 / (IR * U) - r) / (1 - c)
            if v0 > c
            else log(1 - v0)
        )
        ref = minus([0, r, v], diff(N, U))
        ds = [a - b.b - I("1e-8") for a, b in zip(ref, upper)]
        assert max(drives(N, plus(upper, ds), U).values()) < 0
        return p, ds

    def face(self, i):
        return field(i, -self.rad, self.rad, self.energy)

    def blocks(self):
        assert self.rad or self.lo != self.hi
        return super().blocks()


def scan():
    for energy in [0, 2000, 5000, 8000, 10000]:
        for lo, hi in [(-10, 10), (0, 0)]:
            for n in range(12, 2, -1):
                o = Bounded(n=n, rad=10, lo=lo, hi=hi, energy=energy)
                a = Mixture(o)
                proof, failed = a.generate()
                if proof:
                    print(energy, lo, n, len(proof), central(a.d), flush=True)
                    break
            else:
                print(energy, lo, "open", flush=True)


if __name__ == "__main__":
    scan()
