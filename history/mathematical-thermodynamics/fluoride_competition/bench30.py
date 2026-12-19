"""Matched secondary comparisons. Each phase calculation uses its own active simplex."""

from dataclasses import dataclass, replace
import numpy as np
from base30 import MAIN, save, feed
from shell30 import Law, correction
from pathscores import at_tie, groups, highest, PANELS, START
from panels28 import arrays
from portion28 import NOMINAL, HOST_MASS, series
from benchmark import BRANCH
from base30 import prior, HERE


@dataclass(frozen=True)
class Case:
    name: str
    law: Law = None
    proj: str = "kohler"
    off: bool = False

    def crust(self, sys, method="kohler"):
        c = (replace(MAIN, response="off") if self.off else MAIN).crust(sys)
        return replace(c, model=Decorated(c.model, self))


CASES = [
    Case("trace"),
    Case("shared", Law("shared")),
    Case("cloud", Law("cloud")),
    Case("pair", Law("pair")),
    Case("combined", Law("shared+charge+vib")),
    Case("charge", Law("charge")),
    Case("biased", Law("shared", weighted=True)),
    Case("vib", Law("vib")),
    Case("cloudM", Law("cloud"), "muggianu"),
    Case("wall", Law("wall")),
    Case("false4", Law("wall+shared+charge+vib", 4, "free", True), "muggianu", True),
    Case("false8", Law("wall+shared+charge+vib", 8, "free", True), "muggianu", True),
]


def full(x, sys):
    u = np.zeros(4)
    u[["LNKC".index(k) for k in sys]] = x
    return u


class Decorated:
    def __init__(self, m, case):
        self.m = m
        self.case = case

    def __getattr__(self, k):
        return getattr(self.m, k)

    def build(self, x, second=False):
        assert not second
        b = self.m.build(x)
        if (
            self.case.law is None
            or len(self.sys) < 3
            or np.all(np.count_nonzero(x, axis=-1) <= 2)
        ):
            return b
        return Adjust(self, b, np.asarray(x))


class Adjust:
    def __init__(self, m, b, x):
        self.b = b
        self.x = x
        self.case = m.case
        self.sys = m.sys
        self.idx = ["LNKC".index(i) for i in self.sys]

    def point(self, x, t):
        return correction(self.case.law, full(x, self.sys), t, self.case.proj)

    def bulk(self, t):
        assert self.x.ndim == 1 and np.ndim(t) == 0
        return self.b.bulk(t) + self.point(self.x, t)[0]

    def partials(self, t):
        a = self.b.partials(t)
        if self.x.ndim == 1 and np.ndim(t) == 0:
            step = 0.02
            d = self.point(self.x, t)[1]
            dm = self.point(self.x, t - step)[1]
            dp = self.point(self.x, t + step)[1]
            a += np.stack(
                [d, d - t * (dp - dm) / (2 * step), -t * (dm + dp - 2 * d) / step**2]
            )[:, self.idx]
            return a
        # Vector T calls only used for liquidus. Cache a Chebyshev representation
        # for bracketing. Verify at every predicted crossing using direct evaluations.
        if not hasattr(self, "fit"):
            poly = np.polynomial.chebyshev
            ts = poly.chebpts1(16)
            self.arr = self.x.reshape(-1, len(self.idx))
            v = np.array(
                [
                    [self.point(x, 955 + 405 * s)[1][self.idx] for x in self.arr]
                    for s in ts
                ]
            )
            self.fit = poly.chebfit(ts, v.reshape(len(ts), -1), 15).reshape(
                (16,) + self.x.shape
            )
        s = (np.asarray(t) - 955) / 405
        k = np.polynomial.chebyshev.chebval(s[..., None], self.fit, tensor=False)
        a[0] += k
        return a


def errors(z):
    a = np.array(z)
    return [np.sqrt(np.mean(a * a)), np.abs(a).max()] if len(a) else ["", ""]


def boundary(b, x):
    f = b.prepare(x)
    t = highest(f, lo=550.0, scan=True)[0]
    check = max(abs(b.prepare(p)(u).max()) for p, u in zip(x, t))
    if check > 0.003:
        raise ArithmeticError(("interpolation", check))
    return t, check


def compare(q, panels, ties, thermal):
    ierrors = []
    e = []
    printed = []
    check = []
    inv = {}
    for k in START:
        if "R" in k:
            continue
        b = q.crust(k)
        for branch, *_ in START[k]:
            try:
                lab, v, status = at_tie(b, branch)
            except (ValueError, ArithmeticError, np.linalg.LinAlgError):
                v, status = None, "failed"
            ties.append(
                [
                    q.name,
                    k,
                    branch,
                    status,
                    *(
                        [v["kind"], v["t"], v["spill"], *v["x"], *([""] * (4 - len(k)))]
                        if v is not None
                        else [""] * 7
                    ),
                ]
            )
            if status == "ok":
                inv[k, branch] = v
        if k in ["LNK", "LNKC"]:
            continue
        for cut in ["S5", "printed"] if k == "LNC" else ["printed"]:
            rows = [r for r in PANELS if r[1] == k and r[3] == "upper" and r[2] == cut]
            x, y, lab = arrays(rows)
            try:
                t, a = boundary(b, x[:, 0])
            except ValueError:
                panels.append([q.name, k, cut, "failed", "", "", "", "", ""])
                continue
            check.append(a)
            z = t - y[:, 0]
            if cut == "printed":
                printed.extend(z)
            if k != "LNC" or cut == "S5":
                e.extend(z)
            for p, s, w, err in zip(x[:, 0], y[:, 0], t, z):
                panels.append([q.name, k, cut, *p, s, w, err])
    for row in prior.read(
        "matched", folder=HERE.parent / "statistical_network" / "results"
    ):
        if row["name"] != "fixed":
            continue
        v = inv.get((row["sys"], BRANCH[row["source"]]))
        if v and v["kind"] == row["event"]:
            ierrors.append(v["t"] - float(row["T"]))

    def liquidus(k, x):
        try:
            return float(highest(q.crust(k).prepare(x), lo=550.0)[0])
        except ValueError:
            return ""

    hot = liquidus("LNKC", feed(0.10))
    low = inv.get(("LNKC", "light"), {})
    b = q.crust("LNK")
    vals = []
    mass = NOMINAL @ HOST_MASS
    for batch, lowT, h, y, w in series():
        if batch.startswith(("Calvet", "sim")):
            continue
        cp = np.array(
            [
                (b.model.build(NOMINAL).bulk(t)[2] + NOMINAL @ b.model.cp(b.ref)) / mass
                for t in lowT
            ]
        )
        assert np.all(lowT == h)
        vals.extend(cp - y)
        thermal.append([q.name, batch, len(y), cp.mean(), y.mean(), *errors(cp - y)])
    try:
        host = [(u - y) / w for _, _, y, u, w in groups(q, "kohler")]
    except (AssertionError, ValueError):
        host = []
    return [
        q.name,
        len(e),
        *errors(e),
        len(printed),
        *errors(printed),
        len(ierrors),
        *errors(ierrors),
        hot,
        low.get("t", ""),
        low.get("kind", ""),
        len(host),
        *errors(host),
        len(vals),
        *errors(vals),
        max(check, default=""),
    ]


def main():
    rows, panels, ties, therm = [], [], [], []
    for case in CASES:
        print(case.name, flush=True)
        rows.append(compare(case, panels, ties, therm))
        save(
            "scores",
            "name count rms peak alt_count alt_rms alt_peak ties inv_rms inv_peak hot low kind host host_rms host_peak cp cp_rms cp_peak drive_check",
            rows,
        )
        save("panels", "name sys cut a b c obs pred residual", panels)
        save("ties", "name sys branch status kind T spill a b c d", ties)
        save("calorimetry", "name series n prediction observation rms peak", therm)


if __name__ == "__main__":
    main()
