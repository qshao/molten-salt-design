"""Unfitted multicompartment comparison, keeping named data and equilibrium types apart."""

from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.optimize import root
from base28 import save, read, IN, SCORE, metrics
from assembly import Mix, METHODS
from competition import Crust, inv, highest, decode

TRIPLES = ["LNK", "LNR", "LKR", "NKR", "LNC", "LKC", "NKC"]
START = {
    "LNK": [("primary", "L NL KN", [0.47, 0.11, 0.42], 735.0)],
    "LNR": [
        ("light", "L NL LR", [0.44, 0.075, 0.485], 705.0),
        ("heavy", "NL R LR", [0.42, 0.075, 0.505], 700.0),
    ],
    "LKR": [("primary", "L RK LR", [0.45, 0.06, 0.49], 716.0)],
    "NKR": [("primary", "N KN RK", [0.37, 0.58, 0.05], 978.0)],
    "LNC": [
        ("light", "L NL LC", [0.46, 0.1, 0.44], 726.0),
        ("heavy", "NL C LC", [0.37, 0.085, 0.545], 712.0),
    ],
    "LKC": [
        ("light", "L Ks LC", [0.455, 0.23, 0.315], 650.0),
        ("heavy", "Ks Cs LC", [0.4, 0.2, 0.4], 660.0),
    ],
    "NKC": [("primary", "N KN Cs", [0.2, 0.31, 0.49], 835.0)],
    "LNKC": [
        ("light", "L NL KN LC", [0.42, 0.04, 0.21, 0.33], 644.0),
        ("heavy", "NL KN Cs LC", [0.38, 0.04, 0.15, 0.43], 630.0),
    ],
}
MARKER = {
    "OR3.9": "heavy",
    "OR3.9_Dergunov": "heavy",
    "D6_38a": "heavy",
    "D6_38b": "light",
    "D7_55a": "light",
    "D7_55b": "heavy",
}


@lru_cache(None)
def obs(k):
    return [r for r in read("ternary", IN) if r["sys"] == k]


def as_values(rows):
    return np.array([[float(r[k]) for k in ("a", "b", "c")] for r in rows]), np.array(
        [float(r["T"]) for r in rows]
    )


@dataclass(frozen=True)
class Trial:
    label: str
    law: str = "vector"
    rule: str = "noise"
    mode: str = "screen_axial"
    reference: str = "SP"
    ss: str = "solution"
    middle: str = "carry"
    size: str = "edge"
    nc: str = "SP"
    response: str = "off"
    host: bool = False

    def crust(self, sys, method):
        ref = self.reference
        size = self.size
        mid = self.middle if sys[0] == "L" and sys[-1] in "RC" else "carry"
        if mid in ("D", "D_match", "PSsplit") and sys[-1] != "C":
            mid = "carry"
        return Crust(
            Mix(
                sys,
                self.law,
                method,
                size,
                self.rule,
                self.mode,
                self.nc,
                self.response,
                self.host,
            ),
            ref,
            self.ss,
            mid,
        )


def trials():
    yield Trial("static", size="classic")
    yield Trial("axis_old", "legacy", "equal", "pim_trans")
    yield Trial("axis", "legacy")
    yield Trial("vector")
    yield Trial("root", "root")
    yield Trial("budget", "budget")
    yield Trial("root_ion", "root", "charge")
    yield Trial("root_equal", "root", "equal")
    yield Trial("vector_ion", "vector", "charge")
    for label, d in [
        ("D", dict(reference="D")),
        ("PS", dict(middle="PS")),
        ("Dmatch", dict(reference="D", middle="D_match")),
        ("Dfull", dict(reference="D", middle="D")),
        ("fixed", dict(middle="fixed")),
        ("PSsplit", dict(middle="PSsplit")),
        ("joint", dict(ss="joint")),
        ("separate", dict(ss="none")),
        ("henry", dict(ss="henry")),
        ("small", dict(size="short")),
        ("lean", dict(size="compact")),
        ("opposed", dict(nc="SP_opposed_screen")),
        ("NCzero", dict(nc="zero_trans_screen")),
        ("NCaxial", dict(nc="SP_axial_screen")),
    ]:
        yield Trial("root_" + label, "root", **d)


def solid_id(c, phase_list):
    # Translate a list only when its crystals have a defined counterpart.
    if c.ss == "none":
        key = {"NL": "N", "KN": "K", "Ks": "K", "Cs": "C"}
    elif c.ss == "henry":
        key = {"Ks": "K", "Cs": "CK"}
    elif c.ss == "joint":
        key = {"KN": "Ks"} if "Ks" in c.phases else {}
    else:
        key = {}
    return [key.get(p, p) for p in phase_list.split()]


def at_tie(c, branch):
    sys = c.model.sys
    start = next(r for r in START[sys] if r[0] == branch)
    _, phases, x, t = start
    labels = solid_id(c, phases)
    if not set(labels) <= set(c.phases):
        return labels, None, "unavailable"
    if sys == "LKR" and c.ss == "none":
        return labels, None, "unavailable"
    for v, temp in [(x, t), (x, t + 50), (x, t - 40)]:
        try:
            with np.errstate(over="raise", invalid="raise", divide="raise"):
                z = inv(c, labels, v, temp)
            if z["t"] < 550 or z["t"] > 1360:
                continue
            return labels, z, "ok" if z["visible"] else "buried"
        except (ValueError, FloatingPointError, ArithmeticError):
            continue
    return labels, None, "unresolved"


def valley(c):
    """Stationary point on an exposed two-solid line, including joint substitution."""
    k = c.model.sys
    labels = [k[0], "RK"]
    if not set(labels) <= set(c.phases):
        return labels, None, "unavailable"
    p = [c.phases.index(v) for v in labels]
    start = [0.453, 0.036, 0.511] if k == "LKR" else [0.327, 0.075, 0.598]
    temp = 716.0 if k == "LKR" else 939.0

    def eq(z):
        x, t = decode(z)
        d, s, h = c.prepare(x)(t, True)
        u = s[p[1]]
        return np.r_[d[p] / 1.0e3, x[1] / (1 - x[0]) - u[1] / (1 - u[0])]

    try:
        z = root(
            eq,
            np.r_[np.log(np.asarray(start[:-1]) / start[-1]), temp / 100.0],
            tol=1.0e-10,
        )
        x, t = decode(z.x)
        if min(x) < 0.0001 or max(abs(z.fun)) > 1.0e-6 or not 550 < t < 1360:
            return labels, None, "unresolved"
    except (ValueError, FloatingPointError, ArithmeticError):
        return labels, None, "unresolved"
    d, s, h = c.prepare(x)(t, True)
    spill = np.max(np.delete(d, p), initial=-np.inf)
    v = (1 - x[0]) / (1 - s[p[1], 0])
    amt = np.array([1 - v, v])
    result = dict(
        x=x,
        t=t,
        solids=s[p],
        latent=h[p],
        amounts=amt,
        kind="stationary",
        spill=spill,
        visible=spill < 1.0e-4,
        error=np.max(abs(d[p])),
    )
    assert np.max(abs(result["amounts"] @ result["solids"] - x)) < 1.0e-6
    return labels, result, "ok" if result["visible"] else "buried"


def check(x, c, z):
    if z is None:
        return [""] * 5
    if len(z["amounts"]) != len(x):
        return [""] * 5
    b = np.linalg.solve(z["solids"].T, x)
    bound = np.min(b)
    v = z["amounts"]
    # Maximum liquid fraction attainable at a tie when the bulk can start as all solids.
    cap = min(b[v > 0] / v[v > 0]) if bound >= 0 and min(v) >= 0 else np.nan
    return [*b, bound, cap]


def tie_rows(c, key):
    out = {}
    k = c.model.sys
    names = [r[0] for r in START[k]]
    if k in ("NKR", "LKR"):
        names.append("valley")
    for tag in names:
        labels, z, status = valley(c) if tag == "valley" else at_tie(c, tag)
        vals = key + [tag, "+".join(labels), status]
        if z is not None:

            def cast(a):
                return [*a] + [""] * (3 - len(a))

            vals += [
                z["kind"],
                *z["x"],
                z["t"],
                *cast(z["amounts"]),
                *cast(z["latent"]),
                z["spill"],
                z["error"],
            ]
        else:
            vals += [""] * 13
        out[tag] = (vals, z, status)
    return out


def score_at(c):
    rows = obs(c.model.sys)
    x, t = as_values(rows)
    d = c.prepare(x)
    g, p, s, h = highest(d, lo=550.0, scan=True)
    v = d(t)
    # Same event at 730.2 is handled separately in S5.
    return [
        (r, a, u, y - u, c.phases[i], b, latent, r0.max(), c.phases[r0.argmax()])
        for r, a, u, y, i, b, latent, r0 in zip(rows, x, t, g, p, s, h, v, strict=True)
    ]


def execute(trial, method, lookup, calc_ties=True):
    header = [trial.label, method]
    pieces = []
    ties = []
    matches = []
    for k in TRIPLES:
        c = trial.crust(k, method)
        key = header + [k, c.model.count]
        # Skip repeat cases in this batch, including law changes outside a heavy system.
        if c not in lookup:
            lookup[c] = [score_at(c), None]
        observed, a = lookup[c]
        if calc_ties:
            if a is None:
                a = tie_rows(c, [])
                lookup[c][1] = a
            ties.extend([key + q[0] for q in a.values()])
        for r, x, t, e, phase, y, h, g, j in observed:
            src = r["source"]
            width = float(r["width"] or "nan")
            group = (
                "upper"
                if r["event"] == "liquidus"
                else "cool"
                if r["event"] == "cooling"
                else "contact"
            )
            pieces.append(
                key
                + [
                    src,
                    group,
                    r["event"],
                    *x,
                    t,
                    width,
                    t + e,
                    e,
                    e / width,
                    phase,
                    *y,
                    h,
                    g,
                    j,
                ]
            )
            if group != "contact" or not calc_ties:
                continue
            choice = MARKER.get(src, "primary")
            for name in [choice] + (["valley"] if k in ("NKR", "LKR") else []):
                _, z, status = a[name]
                base = key + [src, r["event"], name, status]
                if z is None:
                    matches.append(base + [""] * 15)
                else:
                    v = z["t"] - t
                    matches.append(
                        base
                        + [
                            z["kind"],
                            int(z["kind"] == r["event"]),
                            *z["x"],
                            z["t"],
                            np.max(abs(z["x"] - x)),
                            v,
                            v / width,
                            *check(x, c, z),
                            e,
                        ]
                    )
    scores = []
    for tag in [*TRIPLES, "joint", "contacts", "S5", "OR", "Cs", "Rb"]:
        batch = []
        for r in pieces:
            sys, group = r[2], r[5]
            if group == "cool":
                continue
            if (
                tag == sys
                or tag == "joint"
                or tag == "contacts"
                and group == "contact"
                or tag == "S5"
                and group == "upper"
                or tag == "OR"
                and r[4].startswith("OR")
                or tag == "Cs"
                and sys.endswith("C")
                or tag == "Rb"
                and sys.endswith("R")
            ):
                batch.append(r)
        e = np.array([r[13] for r in batch])
        assert np.allclose(e, [r[12] - r[10] for r in batch])
        i = np.argsort(-abs(e), kind="stable")
        scores.append(
            header
            + [
                tag,
                len(e),
                *metrics(e),
                batch[i[0]][4],
                e[i[0]],
                abs(e[i[1]]) if len(e) > 1 else "",
                sum(abs(e) > 20),
                sum(abs(e) > 50),
            ]
        )
    return pieces, ties, matches, scores


def main():
    vals = [[], [], [], []]
    for method in METHODS:
        lookup = {}
        for i, tr in enumerate(trials()):
            if i >= 9 and method not in ("kohler", "mugg"):
                continue
            for a, b in zip(vals, execute(tr, method, lookup), strict=True):
                a.extend(b)
    key = "trial method sys count "
    save(
        "tri_at",
        key
        + "source group event a b c T width pred err z phase sa sb sc latent max_drive unstable",
        vals[0],
    )
    save(
        "tri_ties",
        key + "branch phases status reaction a b c T B1 B2 B3 H1 H2 H3 spill residual",
        vals[1],
    )
    save(
        "tri_match",
        key
        + "source expected branch status reaction same a b c T max_dx err z b1 b2 b3 min_b cap err_at",
        vals[2],
    )
    save(
        "tri_scores",
        "trial method group n " + SCORE + " source_worst signed second gt20 gt50",
        vals[3],
    )


if __name__ == "__main__":
    main()
