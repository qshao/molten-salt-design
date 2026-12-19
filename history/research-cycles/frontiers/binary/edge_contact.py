"""Recover partial mixing potentials from fixed binary contact data."""

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import sys
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "transfer"))
from base_model import R, c, OUT as TRANSFER

OUT = TRANSFER.parent / "binary"
OUT.mkdir(exist_ok=True)
solid = c.ps.drives.__globals__["solids"]
sol = solid.__globals__
states = c.ps.states
FEEDS = tuple(i for i in c.IDS if c.DATA[i].tag == "anchor")
CONTACT = {(c.DATA[i].s, c.DATA[i].a): i for i in FEEDS}
BINARY = tuple(i for i in c.IDS if len(c.DATA[i].s) == 2)
EUT = {0, 1, 2, 3, 4, 5, 7, 8, 10, 505, 507, 509, 513}
SOLUTION = set(FEEDS) - EUT
assert SOLUTION == {6, 9, 11, 508, 514}
pairs = list(combinations(c.ORDER, 2))


def h(y):
    return y * np.log(y) + (1 - y) * np.log1p(-y)


def system(s, a, p, t):
    return states(s, a, np.asarray(p) * R * t, t)


def drive(s, a, p, t):
    return max((d, k) for k, (d, y) in system(s, a, p, t).items())


def equalizer(s, a, u, t, names):
    """Difference of two support functions is monotone when their domains are ordered."""

    def margin(l):
        D = system(s, a, [l, 0.0], t)
        return D[names[0]][0] - D[names[1]][0]

    L = brentq(margin, -30, 30, xtol=2e-14)
    D = system(s, a, [L, 0.0], t)
    p = np.array([L, 0.0]) - D[names[0]][0] / (R * t)
    lo = D[names[0]][1][0]
    hi = D[names[1]][1][0]
    assert lo < u < hi, (s, a, t, lo, hi, u)
    return p, names, lo, hi, (u - lo) / (hi - lo)


def stationary(s, a, u, t):
    if a == "Cl" and s in ("LN", "NK", "KC"):
        k, A, B = sol["solutions"](s, t)
        name = s
    else:
        assert (s, a) in [("KR", "F"), ("RC", "Cl")]
        # Regular solid. Ordering in the R implementation differs from s.
        k = "R"
        A = 2500.0
        B = 0.0
        name = s.replace("R", "") + "+R"
    x = u if s[0] == k else 1 - u
    slope = np.log(x / (1 - x)) + (A * (1 - 2 * x) + B * x * (2 - 3 * x)) / (R * t)
    if s[0] != k:
        slope = -slope
    l = np.array([slope, 0.0])
    d = c.ps.drives(s, a, np.zeros(2), t)
    l -= np.array([d[k] for k in s]) / (R * t)
    # CsCl has a lower-temperature phase. The dissolved component uses the high branch.
    if a == "Cl" and "C" in s:
        l[s.index("C")] += max(0.0, c.ps.drives.__globals__["trans"](t)) / (R * t)
    D = system(s, a, l, t)
    p = l - D[name][0] / (R * t)
    v = D[name][1][0]
    return p, [name], v, v, 1.0


@dataclass(frozen=True)
class Contact:
    i: int
    s: str
    a: str
    T: float
    x: float
    p: tuple
    names: tuple
    lo: float
    hi: float
    frac_high: float
    valid: bool

    @property
    def kind(self):
        return "stationary" if self.i in SOLUTION else "eutectic"

    @property
    def key(self):
        return self.s + "-" + self.a

    @property
    def w(self):
        return np.array([self.x, 1 - self.x])

    @property
    def gamma(self):
        return np.asarray(self.p) - np.log(self.w)


@lru_cache(None)
def contact(i, dt=0.0, dx=0.0):
    q = c.DATA[i]
    s = q.s
    a = q.a
    t = q.t + dt
    u = q.x[0] + dx
    if i in SOLUTION:
        p, names, lo, hi, frac = stationary(s, a, u, t)
    else:
        if i in [0, 3, 5]:
            names = [s, s[0]]
        elif i in [2, 505]:
            names = [s[1], s]
        elif i in [8, 509]:
            names = [s, s[0]]
        elif i == 513:
            names = ["R+N", "N+R"]
        else:
            names = [s[1], s[0]]
        p, names, lo, hi, frac = equalizer(s, a, u, t, names)
    D = system(s, a, p, t)
    assert max(abs(D[k][0]) for k in names) < 1e-6
    valid = bool(
        max(v[0] for v in D.values()) < 1e-6
        and abs(u - (lo + (hi - lo) * frac)) < 1e-8
        and max(p) < 0
    )
    return Contact(
        i, s, a, float(t), float(u), tuple(p), tuple(names), lo, hi, frac, valid
    )


def show():
    rows = []
    for i in FEEDS:
        r = contact(i)
        D = system(r.s, r.a, r.p, r.T)
        rows.append(
            dict(
                id=i,
                system=r.key,
                kind=r.kind,
                x=r.x,
                T=r.T,
                contacts=" ".join(r.names),
                low=r.lo,
                high=r.hi,
                frac_high=r.frac_high,
                valid=r.valid,
                pA=r.p[0],
                pB=r.p[1],
                lnA=r.gamma[0],
                lnB=r.gamma[1],
                residual_Jmol=max(v[0] for v in D.values()),
                mass_error=r.lo + (r.hi - r.lo) * r.frac_high - r.x,
            )
        )
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "contacts.csv", index=False)
    print(
        f.drop(columns=["residual_Jmol", "mass_error", "T"])
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    show()
