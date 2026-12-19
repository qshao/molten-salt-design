"""Frozen hypotheses for ternary induction, quaternary transfer and retained binary edges."""

from itertools import product
import numpy as np
from base28 import SCORE, metrics, save
from bench import topology, cases
from controls28 import graph, two
from competition import highest
from assembly import METHODS
from quaternary import four
from transfer28 import execute, Trial, START, at_tie, score_at
from evidence import dixon
import phase
from old_edges import old

SIZES = ("compact", "uniform", "shell", "linear", "bridge", "common", "flat")
CASES = (
    "off",
    "born",
    "screen",
    "large:optical:6",
    "large:born:6",
    "all:optical:6",
    "large:optical:shell",
)
K4 = ("LNK", "LNC", "LKC", "NKC", "LNKC")


def isolated():
    for z in product(
        ("all", "large", "light"),
        ("born", "optical", "charge", "screen", "opt_screen"),
        ("2", "4", "6", "shell", "soft"),
    ):
        yield ":".join(z)


def tests():
    for size in SIZES:
        benefit = size in ("flat", "bridge", "common")
        name = "root" if size != "flat" else "static"
        for host in (True, False) if benefit else (False,):
            for response in CASES:
                yield (
                    Trial(name, "root", size=size, response=response, host=host),
                    "kohler",
                )
    for response in isolated():
        if response not in CASES:
            yield Trial("root", "root", size="compact", response=response), "kohler"
    for law, size, method in product(("root", "legacy"), ("bridge", "common"), METHODS):
        for r in ["large:optical:6"]:
            for label, ref, mid in [
                ("A", "SP", "carry"),
                ("B", "D", "D_match"),
                ("C", "SP", "D"),
                ("D", "D", "D"),
            ]:
                if law == "root" and method == "kohler" and label == "A":
                    continue
                yield (
                    Trial(
                        law if label == "A" else law + "_" + label,
                        law,
                        reference=ref,
                        size=size,
                        middle=mid,
                        response=r,
                        host=True,
                    ),
                    method,
                )


def quad():
    scores = []
    ties = []
    estimates = []
    for tr, method in tests():
        s, a, b = four(tr, method)
        scores.append([int(tr.host), *s])
        if b:
            ties.append([int(tr.host), *b])
        estimates.extend([[int(tr.host), *q] for q in a])
    key = "host trial size method response count "
    save(
        "isolation",
        key
        + "status low "
        + SCORE
        + " peak_low_z high10 err_hot hot_z err_cool XRD_low_err XRD_high_err min_L p_Cs z_P delta_mu",
        scores,
    )
    save(
        "isolation_ties",
        key + "status Li Na K Cs T n1 n2 n3 n4 h1 h2 h3 h4 spill residual L_eq",
        ties,
    )
    save(
        "isolation_points",
        key + "xCs S6_low low delta upper phase L min_amount melt_fraction first_lost",
        estimates,
    )


def triples():
    # Compare the same correction on all seven systems with stand-alone ternary coefficients.
    lookup = {}
    vals = [[], [], [], []]
    for r in (
        *CASES,
        "charge",
        "lattice",
        "optical",
        "large:charge:4",
        "all:born:4",
        "light:optical:6",
    ):
        for method in METHODS if r in ("born", "large:optical:6") else ["kohler"]:
            for law in ["root", "legacy", "static"]:
                if law != "root" and method != "kohler":
                    continue
                q = Trial(
                    law,
                    law if law != "static" else "root",
                    size="edge" if law != "static" else "classic",
                    response=r,
                )
                try:
                    data = execute(q, method, lookup)
                except ValueError as e:
                    if "no bracket" not in str(e):
                        raise
                    # Missing rows under extreme extrapolation must be explicit.
                    print("unbracketed", q, method)
                    raise
                for a, b in zip(vals, data, strict=True):
                    a.extend([[r, *row] for row in b])
    key = "response trial method sys count "
    save(
        "field_at",
        key
        + "source group event a b c T width pred err z phase sa sb sc latent max_drive unstable",
        vals[0],
    )
    save(
        "field_ties",
        key + "branch phases status reaction a b c T B1 B2 B3 H1 H2 H3 spill residual",
        vals[1],
    )
    save(
        "field_match",
        key
        + "source expected branch status reaction same a b c T max_dx err z b1 b2 b3 min_b cap err_at",
        vals[2],
    )
    save(
        "field_scores",
        "response trial method group n "
        + SCORE
        + " source_worst signed second gt20 gt50",
        vals[3],
    )


def controls():
    for k, (x, t) in zip(("LN", "LK", "NK"), phase.markers(), strict=True):
        yield k, "earlier", x, t
    for label in ("upper", "square"):
        x, t, *_ = graph(label)
        yield "NC", label, 1 - x, t
    for k in ("NC", "KC"):
        x, t = np.array([[r[4], r[5]] for r in old() if r[:2] == (k, "upper")]).T
        yield k, "SP", x, t
    x, t = np.array([[float(r["K"]), float(r["T"])] for r in dixon(4)]).T
    yield "KC", "S4", x, t
    for label, x, t, w in cases(4):
        if label in ("old", "thesis", "L4", "S3"):
            yield "LC", label, x, t


def restricted():
    scores = []
    at = []
    for size in SIZES:
        for law in ("root", "legacy") if size != "flat" else ("root",):
            host = size in ("flat", "bridge", "common")
            tr = Trial(law, law, size=size, host=host)
            prefix = [size, law]
            for k, n, x, t in controls():
                c = tr.crust(k, "kohler")
                v, i, y, h = highest(c.prepare(two(x)), lo=550.0, scan=True)
                e = v - t
                pos = np.argmax(abs(e))
                scores.append(
                    [*prefix, k, n, c.model.count, len(x), *metrics(e), x[pos], e[pos]]
                )
            edge = tr.crust("LC", "kohler").edge
            marks = topology(edge)
            at.append([*prefix, *[q for row in marks for q in row[1:4]]])
    save(
        "restrictions",
        "size law sys group count n " + SCORE + " worst_x signed",
        scores,
    )
    save("restriction_ties", "size law x1 T1 type1 x2 T2 type2", at)


def samehost():
    rows = []
    lines = []
    stats = []
    for size in SIZES:
        for law in ("root", "legacy") if size != "flat" else ("root",):
            h = size in ("flat", "bridge", "common")
            for r in ("off", "born", "large:optical:6", "large:born:6"):
                tr = Trial(law, law, size=size, host=h, response=r)
                for method in (
                    METHODS
                    if size in ("bridge", "common") and r == "large:optical:6"
                    else ["kohler"]
                ):
                    key = [size, law, int(h), method, r]
                    acc = []
                    for k in K4[:-1]:
                        c = tr.crust(k, method)
                        d = score_at(c)
                        e = np.array([a[3] for a in d if a[0]["event"] != "cooling"])
                        acc.extend(e)
                        stats.append(key + [k, len(e), *metrics(e)])
                        for a, x, t, v, p, y, latent, g, j in d:
                            rows.append(key + [k, a["source"], t, t + v, v, p, latent])
                        for name, *_ in START[k]:
                            label, z, s = at_tie(c, name)
                            lines.append(
                                key
                                + [k, name, s]
                                + (
                                    [
                                        z["kind"],
                                        *z["x"],
                                        z["t"],
                                        min(z["amounts"]),
                                        z["spill"],
                                    ]
                                    if z
                                    else [""] * 7
                                )
                            )
                    stats.append(key + ["joint", len(acc), *metrics(np.array(acc))])
    fields = "size law host method response sys "
    save("shared_points", fields + "source T predicted error phase L", rows)
    save("shared_scores", fields + "n " + SCORE, stats)
    save("shared_ties", fields + "branch status type a b c T min_amount spill", lines)


if __name__ == "__main__":
    triples()
    restricted()
    samehost()
    quad()
