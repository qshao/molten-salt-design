# ruff: noqa: F401,E402
"""Constrained local response with binomial environmental probabilities."""

import sys
from pathlib import Path
from functools import partial
from dataclasses import dataclass, replace
import numpy as np
from math import comb

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parent / "fluoride_competition"))
from base30 import MAIN, prior, feed, X, R
from shell30 import correction, Law, CN
from gates30 import TEST, FEED, V, Y, fixed, pressure
from bench30 import Decorated, Adjust, full, compare
from pathscores import at_tie, highest
from portion28 import EXACT

save = partial(prior.save, folder=HERE / "results")
LINK = "shared+charge+vib"


@dataclass(frozen=True)
class Model:
    name: str
    key: str = ""
    gate: str = ""
    weighted: bool = False
    proj: str = "kohler"
    fast: bool = False

    @property
    def law(self):
        return self.key or None

    def crust(self, sys, method="kohler"):
        c = MAIN.crust(sys)
        assert c.model.count <= 10
        return replace(c, model=Context(c.model, self))


class Context(Decorated):
    def build(self, x, second=False):
        assert not second
        x = np.asarray(x)
        b = self.m.build(x)
        if not self.case.key or np.all(np.count_nonzero(x, axis=-1) <= 2):
            return b
        return Response(self, b, x)


class Response(Adjust):
    def partials(self, t):
        if getattr(self.case, "fast", False) and self.x.ndim == 1 and np.ndim(t) == 0:
            b = self.b.partials(t)
            b[0] += self.point(self.x, t)[1][self.idx]
            return b
        return super().partials(t)

    def point(self, x, t):
        return change(self.case, full(x, self.sys), float(t))


def activation(m, x):
    if not m.gate:
        return 1.0, np.zeros(4)
    w = CN if m.weighted else np.ones(4)
    p = x * w / (x @ w)
    c = p[3]
    dc = w / (w @ x) * (np.eye(4)[3] - c)
    if m.gate == "mixed":
        # Probability that both Na and Cs occur among six contacts.
        n = p[1]
        dn = w / (w @ x) * (np.eye(4)[1] - n)
        a = 1 - (1 - c) ** 6 - (1 - n) ** 6 + (1 - n - c) ** 6
        da = 6 * ((1 - c) ** 5 * dc + (1 - n) ** 5 * dn - (1 - n - c) ** 5 * (dn + dc))
        return a, da
    k = int(m.gate)
    return sum(comb(6, i) * c**i * (1 - c) ** (6 - i) for i in range(k, 7)), 6 * comb(
        5, k - 1
    ) * c ** (k - 1) * (1 - c) ** (6 - k) * dc


def change(m, x, t):
    if not m.key:
        return np.zeros(3), np.zeros(4)
    b, db = correction(Law(m.key), x, t, m.proj)
    a, da = activation(m, x)
    return a * b, a * db + b[0] * (da - x @ da)


def models():
    yield Model("trace")
    for key in ("shared", "cloud", "charge", LINK, "wall"):
        for proj in ["kohler", "muggianu"]:
            label = ("combined" if key == LINK else key) + (
                "M" if proj == "muggianu" else ""
            )
            yield Model(label, key, proj=proj)
            for gate in ["1", "2", "3", "mixed"]:
                for w in [False, True]:
                    yield Model(
                        label + "_" + gate + ("_cn" if w else ""), key, gate, w, proj
                    )


ALL = {m.name: m for m in models()}


def screen():
    rows = []
    base = fixed("trace", TEST, 661.2)
    for name, m in ALL.items():
        a, b, c = [change(m, u, TEST)[0][0] for u in (X, Y, V)]
        mu = change(m, FEED, 900)[1][-1]
        d = change(m, X, 661.2)[0][0]
        p = pressure(mu + base[-1])
        low = at_tie(m.crust("LNKC"), "light")
        event = low[1]["t"] if low[2] == "ok" and low[1]["kind"] == "eutectic" else ""
        hot = highest(m.crust("LNKC").prepare(feed(0.10)), lo=550.0)[0]
        rows.append(
            [
                name,
                a,
                b,
                c,
                mu,
                p,
                base[0] + a,
                base[1] + b,
                base[2] + c,
                base[3] + d,
                event,
                hot,
                int(0.502 <= p <= 0.538 and abs(hot - 729.5) <= 3),
            ]
        )
    save("screen", "model X Y V dmu P DX DY DV BX low hot pass_PH", rows)


if __name__ == "__main__":
    screen()
