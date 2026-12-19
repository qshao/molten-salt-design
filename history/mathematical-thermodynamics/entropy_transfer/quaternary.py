"""FLiNaK + CsF and the S5 lower event. Distinguish peaks, two boundaries and pressure."""

from dataclasses import replace
import numpy as np
from base28 import save, metrics, SCORE
from assembly import METHODS, MONO, Mix
from competition import highest
from evidence import dixon
from fields28 import LOCAL
from transfer28 import Trial, at_tie
from vapor28 import feed, U, compare, T


def lever(c, x, which="light"):
    labels, z, status = at_tie(c, which)
    if status != "ok" or z["kind"] != "eutectic":
        return status if status != "ok" else z["kind"], z, None
    b = np.linalg.solve(z["solids"].T, x.T).T
    p = z["amounts"]
    f = np.divide(b, p, out=np.full_like(b, np.inf), where=p > 0)
    fraction = f.min(axis=-1)
    if min(fraction) < 0:
        return "outside", z, None
    i = f.argmin(axis=-1)
    return "ok", z, (b.min(axis=-1), fraction, [labels[j] for j in i])


def main4():
    for size in ("compact", "uniform"):
        for method in METHODS:
            for law in MONO:
                for response in ("off", "born"):
                    yield Trial(law, law, size=size, response=response), method
            if method in ("kohler", "mugg"):
                for response in ("off", "born"):
                    for label, params in [
                        ("prior", dict(law="legacy", rule="equal", mode="pim_trans")),
                        ("D", dict(reference="D")),
                        ("match", dict(reference="D", middle="D_match")),
                        ("Dfull", dict(reference="D", middle="D")),
                        ("PS", dict(middle="PS")),
                        ("fixed", dict(middle="fixed")),
                        ("joint", dict(ss="joint")),
                        ("henry", dict(ss="henry")),
                        ("charge", dict(rule="charge")),
                        ("optics", dict(mode="volume_axial")),
                    ]:
                        yield (
                            replace(
                                Trial(label, "root", size=size, response=response),
                                **params,
                            ),
                            method,
                        )
                for response in LOCAL:
                    if response != "born":
                        yield (
                            Trial("root", "root", size=size, response=response),
                            method,
                        )


def cases():
    for m in (
        Mix("LNKC", law, mode="screen_axial", size=size, method=method, response=r)
        for law in MONO
        for method in METHODS
        for size in ("compact", "uniform")
        for r in ("off", *LOCAL)
    ):
        yield [
            m.law,
            m.size,
            m.method,
            m.response,
            m.count,
            *compare(m),
            m.build(feed(U), True).curvature(T),
        ]


VAP = "LN LK LC NK NC KC mu Hpartial Cpartial gamma p1 p2 species Cs_sum ratio z delta_mu delta_high"


def four(tr, method):
    c = tr.crust("LNKC", method)
    m = c.model
    data = dixon(6, "LiCsF2 MP")
    x = np.array([[float(r[k]) for k in ("Li", "Na", "K", "Cs")] for r in data])
    assert np.max(abs(x - feed(x[:, -1]))) < 1.0e-10
    y = np.array([float(r["T"]) for r in data])
    z, p, s, h = highest(c.prepare(x), lo=550.0, scan=True)
    status, w, a = lever(c, x)
    t = w["t"] if a else np.nan
    key = [tr.label, m.size, m.method, m.response, m.count]
    lower = [np.nan] * 5
    if a:
        lower = metrics(t - y)
    width = 3.0
    ph = compare(m)
    upper = float(dixon(6)[0]["T"])
    cool = float(dixon(6, mode="cool")[0]["T"])
    score = key + [
        status,
        t,
        *lower,
        lower[-1] / 2.4,
        z[-1],
        z[-1] - upper,
        (z[-1] - upper) / width,
        z[-1] - cool,
        t - 716.0,
        z[2] - 792.0,
        min(h),
        ph[-5],
        ph[-3],
        ph[-2],
    ]
    raw = []
    tie = None
    if w:
        tie = key + [
            status,
            *w["x"],
            w["t"],
            *w["amounts"],
            *w["latent"],
            w["spill"],
            w["error"],
            w["amounts"] @ w["latent"],
        ]
    for i, r in enumerate(data):
        value = [a[0][i], a[1][i], a[2][i]] if a else [""] * 3
        raw.append(
            key + [x[i, -1], y[i], t, t - y[i], z[i], c.phases[p[i]], h[i], *value]
        )
    return score, raw, tie


def five():
    r = dixon(5, "eutectic")[0]
    y = float(r["T"])
    x = np.array([[float(r[k]) for k in ("Li", "Na", "Cs")]])
    for rule in METHODS:
        for law in (*MONO, "classic"):
            for res in ("off", "born"):
                tr = Trial(
                    law,
                    law if law != "classic" else "vector",
                    size="classic" if law == "classic" else "edge",
                    response=res,
                )
                c = tr.crust("LNC", rule)
                s, z, p = lever(c, x)
                if p:
                    yield [
                        law,
                        rule,
                        res,
                        s,
                        z["t"],
                        z["t"] - y,
                        p[0][0],
                        p[1][0],
                        p[2][0],
                    ]
                else:
                    yield [law, rule, res, s, *[""] * 5]


def main():
    save("pressure", "law size method response count " + VAP + " K", cases())
    scores = []
    obs = []
    at = []
    for tr, method in main4():
        a, b, c = four(tr, method)
        scores.append(a)
        obs.extend(b)
        if c:
            at.append(c)
    key = "trial size method response count "
    save(
        "four_ties",
        key + "status Li Na K Cs T n1 n2 n3 n4 h1 h2 h3 h4 spill residual L_eq",
        at,
    )
    save(
        "four_bounds",
        key + "xCs S6_low low delta upper phase L min_amount melt_fraction first_lost",
        obs,
    )
    save(
        "four_scores",
        key
        + "status low "
        + SCORE
        + " peak_low_z high10 err_hot hot_z err_cool XRD_low_err XRD_high_err min_L p_Cs z_P delta_mu",
        scores,
    )
    save("S5_low", "law method response status T err min_b cap first_lost", five())


if __name__ == "__main__":
    main()
