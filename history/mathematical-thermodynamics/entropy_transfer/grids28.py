"""Independent finite simplex checks. Retain counterexamples including metastable ones."""

from itertools import combinations
import numpy as np
from base28 import save
from competition import highest
from vapor28 import feed
from transfer28 import TRIPLES, Trial, as_values, obs, START, at_tie
from isolated28 import K4


def grid(n, m):
    s = np.array(list(combinations(range(1, m), n - 1)))
    edge = np.zeros((len(s), 1))
    return np.diff(np.c_[edge, s, edge + m], axis=1) / m


def checks():
    for r in (
        "off",
        "born",
        "charge",
        "screen",
        "optical",
        "large:optical:6",
        "all:born:4",
        "large:charge:4",
    ):
        for k in TRIPLES:
            yield Trial("root", "root", response=r), k, "kohler"
    for k in TRIPLES:
        for m in ["last", "mugg", "volume"]:
            yield Trial("root", "root", response="born"), k, m
        for r in ["off", "all:born:4"]:
            yield Trial("static", "root", size="classic", response=r), k, "kohler"
        yield Trial("vector", "vector"), k, "kohler"
    for size in ("compact", "bridge", "common", "uniform"):
        for k in K4:
            for r in ("off", "large:optical:6", "born"):
                yield (
                    Trial(
                        "root",
                        "root",
                        response=r,
                        size=size,
                        host=size in ("bridge", "common"),
                    ),
                    k,
                    "kohler",
                )
    for k in K4:
        for m in ("mugg", "first", "last", "optical", "radius", "volume"):
            yield (
                Trial(
                    "root", "root", size="common", response="large:optical:6", host=True
                ),
                k,
                m,
            )
        yield (
            Trial(
                "legacy_C",
                "legacy",
                size="bridge",
                response="large:optical:6",
                host=True,
                middle="D",
            ),
            k,
            "first",
        )
        yield (
            Trial(
                "static", "root", size="flat", response="large:optical:shell", host=True
            ),
            k,
            "kohler",
        )


def screen(c, mesh=None):
    k = c.model.sys
    n = len(k)
    if mesh is None:
        mesh = 34 if n == 3 else 16
    x = grid(n, mesh)
    stress = (
        as_values(obs(k))[0]
        if n == 3
        else feed(np.array([0.01, 0.03, 0.043, 0.05, 0.1]))
    )
    vals = [x, stress]
    for tag, *_ in START[k]:
        _, z, status = at_tie(c, tag)
        if z is not None:
            vals.append(z["x"][None])
    x = np.concatenate(vals)
    b = c.model.build(x, second=True)
    d = c.prepare(x)
    temp = np.arange(550.0, 1361.0, 10.0)[:, None]
    g = d(temp).max(axis=-1)
    pos = g >= 0
    changes = np.count_nonzero(pos[1:] != pos[:-1], axis=0)
    assert g[-1].max() < 0
    valid = pos.any(axis=0)
    p = x[valid]
    t, j, s, h = highest(c.prepare(p), lo=550.0, steps=26, scan=True)
    cav = c.model.build(p, True).curvature(t)
    kmin = b.curvature(temp)
    cp = b.bulk(temp)[2] + x @ c.model.cp(c.ref)
    u, v = np.unravel_index(kmin.argmin(), kmin.shape)
    # One witness of negative curvature on the upper liquid side.
    exposed = np.where(pos, np.inf, kmin)
    w, y = np.unravel_index(exposed.argmin(), exposed.shape)

    def row(a):
        return [*a, *[""] * (4 - len(a))]

    return [
        len(x),
        mesh,
        sum(~valid),
        sum(changes > 1),
        changes.max(),
        cp.min(),
        kmin[u, v],
        temp[u, 0],
        *row(x[v]),
        exposed[w, y],
        temp[w, 0],
        *row(x[y]),
        cav.min(),
        sum(cav <= 0),
        t.min(),
        t.max(),
        h.min(),
        sum(h <= 0),
        g[0].min(),
        g[-1].max(),
    ]


def main():
    rows = []
    for tr, k, m in checks():
        c = tr.crust(k, m)
        rows.append(
            [
                tr.label,
                k,
                m,
                tr.size,
                int(tr.host),
                tr.response,
                c.model.count,
                *screen(c),
            ]
        )
    save(
        "simplex",
        "trial sys method size host response count n mesh missing multi max_changes Cp_min kmin T a b c d exposed_K T_ex ea eb ec ed boundary_K unstable T_min T_max latent_min reversed bottom top",
        rows,
    )


if __name__ == "__main__":
    main()
