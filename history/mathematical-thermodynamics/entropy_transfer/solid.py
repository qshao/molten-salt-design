"""Translate archived formation reactions into compound drives.
No liquid coefficients. Alignment uses the historical equimolar free-energy gap.
"""

from dataclasses import dataclass
from functools import lru_cache
from scipy.interpolate import BPoly
from scipy.optimize import brentq
import numpy as np
from base28 import save
import heavy_transfer as ht
from lattice import E, vibration
from binary import Edge, inherited, direct_contact
from bench import calc, topology, SCORE_FIELDS, JUNCTION_FIELDS
from phase_reference import compound_sp, fusion, split


@lru_cache(None)
def curve(j):
    """Piecewise thermal interpolation of archived harmonic modes.
    G, dG/dT and d²G/dT² are known. Use exact knot conditions throughout.
    """
    t = np.arange(280.0, 1501.0, 10.0)
    g, h, c = vibration(j, t)
    return BPoly.from_derivatives(t, np.c_[g, (g - h) / t, -c / t], extrapolate=False)


def harmonic(j, t):
    f = curve(j)
    v = f(t)
    return np.stack([v, v - t * f(t, 1), -t * f(t, 2)])


def switch(t):
    # only a sensitivity. Treat the harmonic record as the alpha form
    t = np.asarray(t, float)
    y = split(t)
    return np.where(y[0] < 0, y, 0.0)


@dataclass(frozen=True)
class Crystal(Edge):
    anchor: str = "none"
    transform: bool = False

    def __post_init__(self):
        if (self.j, self.middle) not in E and self.middle != "zero":
            raise ValueError(self.middle)
        if self.anchor not in ("none", "keepH", "keepS", "keepVib", "carryVib"):
            raise ValueError(self.anchor)

    def raw(self, t):
        if self.middle == "zero":
            return np.zeros((3,) + np.shape(t))
        a = harmonic(self.j, t)
        a[:2] += E[self.j, self.middle]
        if self.transform:
            a += switch(t)
        return a

    def pure(self, t):
        return (fusion(0, t, self.ref) + fusion(self.j, t, self.ref)) / 2

    def alignment(self):
        """Add A + BT to G_form. Report the implied coefficient budget."""
        if self.anchor == "none":
            return 0.0, 0.0
        t = ht.REF[self.j][0]
        d = self.pure(t) - compound_sp(self.j, t) - self.raw(t)
        g = d[0] + self.shift() * t
        h = d[1]
        if self.anchor == "keepH":
            return 0.0, g / t
        if self.anchor == "keepS":
            return g, 0.0
        if self.anchor == "carryVib":
            # Preserve G and H of carried reference at Tb, replace delta Cp only
            return h, (g - h) / t
        # Preserve G and H of reference reaction at Tb without carrying melt shift
        return h, (d[0] - h) / t

    def formation(self):
        a, b = self.alignment()

        def at(t):
            t = np.asarray(t, float)
            return self.raw(t) + np.stack([a + b * t, a + 0 * t, 0 * t])

        return at

    def standard(self):
        reaction = self.formation()

        def at(t):
            f = fusion(0, t, self.ref)
            u = fusion(self.j, t, self.ref)
            return np.stack([f, u, 0.5 * (f + u) - reaction(t)])

        return at


def make(base, model, anchor="none", trans=False):
    return Crystal(base.j, base.label, base.excess, base.ref, model, anchor, trans)


def scan():
    contacts = []
    entries = []
    results = []
    checks = []
    for j in (3, 4):
        tb = ht.REF[j][0]
        temps = np.arange(285.0, 1446.0, 20.0)
        err = np.max(abs(harmonic(j, temps) - vibration(j, temps)), axis=1)
        checks.append([j, *err])
        for key in ("coherent", "trace"):
            for ref in ["SP", "D"] if j == 4 else ["SP"]:
                base = inherited(j, key, ref=ref)
                tp = direct_contact(base)[1]
                for name in ["PS", "MP25", "JARVIS"] if j == 3 else ["PS", "MP25"]:
                    for anchor in ("none", "keepH", "keepS", "carryVib", "keepVib"):
                        for switch_on in [False, True] if j == 4 else [False]:
                            if (
                                name != "PS"
                                and anchor in ["carryVib", "keepVib", "keepS"]
                            ) or (switch_on and name != "PS"):
                                continue
                            e = make(base, name, anchor, switch_on)
                            form = e.formation()
                            head = [j, key, ref, name, anchor, int(switch_on)]
                            xa, ta, dc = direct_contact(e)
                            assert abs(ta - tp) < 1.0e-5
                            a, b = e.alignment()
                            g, h, c = form(tb)
                            root_T = []
                            ts = np.linspace(298.15, tb, 201)
                            y = form(ts)[0]
                            for left, r in zip(
                                ts[:-1][y[1:] * y[:-1] < 0],
                                ts[1:][y[1:] * y[:-1] < 0],
                                strict=True,
                            ):
                                if form(left)[0] * form(r)[0] < 0:
                                    root_T.append(brentq(lambda t: form(t)[0], left, r))
                            entries.append(
                                head
                                + [
                                    a,
                                    -b,
                                    g,
                                    h,
                                    c,
                                    (h - g) / tb,
                                    form(298.15)[0],
                                    form(298.15)[1],
                                    len(root_T),
                                    *[(root_T + [np.nan, np.nan])[k] for k in (0, 1)],
                                    xa,
                                    ta,
                                    dc,
                                ]
                            )
                            if dc > 0:
                                for row in topology(e):
                                    contacts.append(head + row)
                            for r in calc(e, False)[0]:
                                results.append(head + r)
    p = "j liquid pure formation anchor split "
    save("crystal_check", "j errG errH errC", checks)
    save(
        "crystal_phases",
        p + "dH dS G H C S G298 H298 crossings T1 T2 xdirect Tdirect drive",
        entries,
    )
    save("crystal_points", p + JUNCTION_FIELDS, contacts)
    save("crystal_score", p + SCORE_FIELDS, results)


if __name__ == "__main__":
    scan()
